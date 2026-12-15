/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2024 Erik Garrison
    Copyright © 2020-2024 Pjotr Prins
    Copyright © 2024 Andrea Guarracino

    This software is published under the MIT License. See the LICENSE file.
*/

#include <algorithm>
#include <numeric>
#include <condition_variable>
#include <deque>
#include <map>
#include <mutex>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
#include <iostream>
#include <cstdlib>
#include <sstream>

#include <getopt.h>
#ifdef WFA_PARALLEL
#include <omp.h>
#endif

#include "Variant.h"
#include "vcf-wfa.h"
#include "convert.h"
#include "split.h"
#include "progress.h"

using namespace std;
using namespace vcflib;

#define ALLELE_NULL2 -200 // large number brings out issues

typedef vector<int> Genotypes;
typedef vector<Genotypes> RecGenotypes;

struct SampleGenotype {
    Genotypes alleles;
    string separators;
};

int parseCount(const string& value) {
    return value == "." ? -1 : stoi(value);
}

double parseFraction(const string& value) {
    return value == "." ? -1 : stod(value);
}

int parseAllele(const string& allele) {
    return allele.empty() || allele == "." ? ALLELE_NULL2 : stoi(allele);
}

struct Primitive {
    long position;
    string ref, alt;
};

bool isAnchoredIndel(const Primitive& p) {
    return p.ref.size() != p.alt.size() && min(p.ref.size(), p.alt.size()) == 1 && p.ref.front() == p.alt.front();
}

// Shift an anchored indel left within the record's REF, but not past the end
// of the previous variant on the same ALT.
Primitive leftAligned(Primitive p, const string& recordRef, long recordPosition, long leftmostAnchor) {
    if (isAnchoredIndel(p)) {
        while (p.position > leftmostAnchor && p.ref.back() == p.alt.back()) {
            const char previousBase = recordRef[p.position - 1 - recordPosition];
            p.ref.pop_back();
            p.alt.pop_back();
            p.ref.insert(p.ref.begin(), previousBase);
            p.alt.insert(p.alt.begin(), previousBase);
            --p.position;
        }
    }
    return p;
}

// The parts of a record that decide, in input order, whether it is decomposed;
// the full parse is left to the worker threads.
struct RecordOutline {
    size_t fields = 0;
    string contig, id, parent;
    bool has_parent = false;
    int level = 0;
    long position = 0;
    size_t ref_length = 0;
};

// The first value of an INFO key, read the way Variant::parse reads it.
pair<bool, string> firstInfoValue(string_view info, string_view key) {
    pair<bool, string> value{false, ""};
    size_t start = 0;
    while (!value.first && start <= info.size()) {
        const size_t end = min(info.find(';', start), info.size());
        const string_view field = info.substr(start, end - start);
        const size_t equals = field.find('=');
        if (field.substr(0, equals) == key && equals != string_view::npos) {
            const string_view values = field.substr(equals + 1);
            value = {true, string(values.substr(0, values.find(',')))};
        }
        start = end + 1;
    }
    return value;
}

RecordOutline outlineOf(const string& line) {
    RecordOutline outline;
    const string_view record(line);
    size_t start = 0;
    while (start <= record.size()) {
        const size_t end = min(record.find('\t', start), record.size());
        const string_view field = record.substr(start, end - start);
        switch (outline.fields) {
            case 0: outline.contig = field; break;
            case 1: outline.position = strtoll(string(field).c_str(), nullptr, 10); break;
            case 2: outline.id = field; break;
            case 3: outline.ref_length = field.size(); break;
            case 7: {
                tie(outline.has_parent, outline.parent) = firstInfoValue(field, "PS");
                const auto level = firstInfoValue(field, "LV");
                outline.level = level.first ? atoi(level.second.c_str()) : 0;
                break;
            }
            default: break;
        }
        ++outline.fields;
        start = end + 1;
    }
    return outline;
}

// vcfwave writes its own values for these fields, so its definition replaces
// any the input header already has.
void setInfoHeader(VariantCallFile& variantFile, const string& id, const string& definition) {
    const string prefix = "##INFO=<ID=" + id + ",";
    vector<string> kept;
    for (const auto& line: split(variantFile.header, '\n')) {
        if (line.rfind(prefix, 0) != 0) {
            kept.push_back(line);
        }
    }
    variantFile.header = join(kept, "\n");
    variantFile.addHeaderLine(prefix + definition);
}

SampleGenotype parseGenotype(const string& genotype) {
    SampleGenotype parsed;
    string allele;
    for (const char c : genotype) {
        if (c == '|' || c == '/') {
            parsed.alleles.push_back(parseAllele(allele));
            parsed.separators += c;
            allele.clear();
        } else {
            allele += c;
        }
    }
    parsed.alleles.push_back(parseAllele(allele));
    return parsed;
}

void printSummary(char** argv) {
    const std::string text = R"(
usage: vcfwave [options] [file]

Realign reference and alternate alleles with WFA, parsing out the
'primitive' alleles into multiple VCF records. New records have IDs that
reference the source record ID.  Genotypes/samples are handled
correctly. A SNP or MNP call is set missing (.) on a haplotype whose own
deletion from the same source record covers it. An allele produced by
several ALTs becomes one record, with AT kept only when it comes from a
single ALT. Indels are left-aligned within the source record's REF.

Alleles of 10 kb or more are aligned approximately by default. In a
record with such an allele and more than one ALT, an ALT can be aligned
to a similar ALT and that alignment composed with the other ALT's
alignment to REF (-C). Any alignment whose score passes the -S limit,
in practice one of long, divergent alleles, is finished piecewise. The
output is lossless, but it is not always the cheapest alignment, and it
depends on the order of the ALTs. For exact alignment use -C 0 -S 0,
which can take hours on records with many long ALTs.

options:
    -p, --wf-params PARAMS  use the given BiWFA params (default: 0,19,39,3,81,1)
                            format=match,mismatch,gap1-open,gap1-ext,gap2-open,gap2-ext
    -f, --tag-parsed FLAG   Annotate decomposed records with the source record position
                            (default: ORIGIN).
    -L, --max-length LEN    Do not manipulate records in which either the ALT or
                            REF is longer than LEN (default: unlimited).
    -K, --inv-kmer K        Length of k-mer to use for inversion detection sketching (default: 17).
    -I, --inv-min LEN       Minimum allele length to consider for inverted alignment (default: 64).
    -t, --threads N         Decompose up to N records in parallel (default 1); output order
                            is preserved. Records read ahead and output waiting to be
                            written are held to 64 MB, which the output of the N records
                            being decomposed can exceed; the memory a record needs while
                            it is decomposed is not limited.
    -w, --wfa-threads M     Legacy: M cores inside each WFA alignment, one record at a time
                            (default 1). Mutually exclusive with -t.
    -C, --chain-length LEN  In records with an allele of LEN bp or more, align each ALT to the
                            most similar allele already aligned and carry that alignment over
                            to REF, instead of aligning every ALT to REF. Faster, but
                            approximate and dependent on ALT order (default: 10000;
                            0 turns it off).
    -S, --max-score N       Stop an alignment to REF once its score is N above the cost of
                            one gap spanning the length difference, then align the allele
                            piecewise between k-mers it shares uniquely with REF. A piece
                            that still passes the limit, or whose lengths differ by 50 kb and
                            by more than the shorter one, becomes one replacement. Output
                            stays lossless, but is approximate where the limit is hit
                            (default: 20000; 0 means no limit).
    --keep-nested           Also decompose records nested in another record (LV>0 with a PS
                            parent, as written by vg deconstruct -a). By default they are
                            dropped when their parent is written, decomposed or as is
                            (-L), because the parent already contains that variation.
    --drop-at               Drop INFO/AT, the graph paths of REF and the source ALT, from
                            decomposed records. It describes the whole source allele and can
                            dominate the output size; ORIGIN still links each record to its
                            source. Records written whole keep AT.
    --quiet                 Do not display progress bar.
    -d, --debug             Debug mode.

Note the -k,--keep-info switch is no longer in use and ignored.

Environment:
    VCFWAVE_TIMING          If set, write one tab-separated TIMING line per alignment to
                            stderr: kind, position, target length (REF, or the ALT a hop
                            aligns to), ALT length, seconds and score (-1 if stopped).
    VCFWAVE_WINDOW_BYTES    Hold this many bytes instead of 64 MB of input read ahead and
                            output waiting to be written (see -t).

Type: transformation
)";

    cerr << text;

    exit(0);
}

int main(int argc, char** argv) {

    bool includePreviousBaseForIndels = true;
    bool useMNPs = true;
    string parseFlag = "ORIGIN";
    string algorithm = "WF";
    string paramString = "0,19,39,3,81,1";
    int maxLength = 0;
    bool keepInfo = false;
    bool keepGeno = false;
    bool useWaveFront = true;
    bool nextGen  = true; // postprocessing is the default now
    bool quiet    = false;
    bool debug    = false;
    bool keepNested = false;
    bool keepAT = true;
    WfaChainOptions chainOptions;
    chainOptions.minLength = 10000;
    chainOptions.maxScore = 20000;

    int thread_count = 1;
    int wfa_thread_count = 1;
    int inv_sketch_kmer = 17;
    int min_inv_len = 64;

    VariantCallFile variantFile;

    // int y = MIN(2,3);
    // auto a = DNA_CHAR_A;
    int c;
    while (true) {
        static struct option long_options[] =
            {
                /* These options set a flag. */
                //{"verbose", no_argument,       &verbose_flag, 1},
                {"help", no_argument, nullptr, 'h'},
                {"wf-params", required_argument, nullptr, 'p'},
                {"max-length", required_argument, nullptr, 'L'},
                {"inv-kmer", required_argument, nullptr, 'K'},
                {"inv-min", required_argument, nullptr, 'I'},
                {"tag-parsed", required_argument, nullptr, 'f'},
                {"keep-info", no_argument, nullptr, 'k'},
                {"keep-geno", no_argument, nullptr, 'g'},
                {"threads", required_argument, nullptr, 't'},
                {"wfa-threads", required_argument, nullptr, 'w'},
                {"nextgen", no_argument, nullptr, 'n'},
                {"quiet", no_argument, nullptr, 'q'},
                {"debug", no_argument, nullptr, 'd'},
                {"keep-nested", no_argument, nullptr, 'N'},
                {"drop-at", no_argument, nullptr, 1002},
                {"chain-length", required_argument, nullptr, 'C'},
                {"max-score", required_argument, nullptr, 'S'},
                {nullptr, 0, nullptr, 0}
            };
        /* getopt_long stores the option index here. */
        int option_index = 0;

        c = getopt_long (argc, argv, "nqdhkt:w:L:p:K:I:f:C:S:",
                         long_options, &option_index);

        if (c == -1)
            break;

        switch (c) {

	    case 'k':
            keepInfo = true;
            break;

	    case 'g':
            keepGeno = true;
            break;

        case 'p':
            paramString = optarg;
            break;

        case 't':
            thread_count = atoi(optarg);
            break;

        case 'w':
            wfa_thread_count = atoi(optarg);
            break;

        case 'n':
            nextGen = true;
            break;

        case 'q':
            quiet = true;
            break;

        case 'd':
            debug = true;
            break;

        case 'N':
            keepNested = true;
            break;

        case 1002:
            keepAT = false;
            break;

        case 'C':
            chainOptions.minLength = atol(optarg);
            break;

        case 'S':
            chainOptions.maxScore = atoi(optarg);
            break;

        case 'h':
            printSummary(argv);
            break;

	    case 'f':
            parseFlag = optarg;
            break;

        case 'L':
            maxLength = atoi(optarg);
            break;

        case 'K':
            inv_sketch_kmer = atoi(optarg);
            break;

        case 'I':
            min_inv_len = atoi(optarg);
            break;

        case '?':
            printSummary(argv);
            exit(1);
            break;

        default:
            abort ();
        }
    }

    // -t (parallel records, WFA single-threaded) and -w (one record at a time,
    // WFA multi-threaded) are mutually exclusive: combining them would require
    // nested OpenMP, and the WFA-threaded path never outperforms record-level
    // parallelism anyway. Keeping them exclusive means the -w path runs the
    // record loop single-threaded, so WFA's threads are not nested.
    if (thread_count > 1 && wfa_thread_count > 1) {
        cerr << "vcfwave: -t/--threads and -w/--wfa-threads are mutually exclusive "
             << "(use -t to parallelise across records, or -w for the legacy "
             << "per-alignment threading)." << endl;
        exit(1);
    }

    #ifdef WFA_PARALLEL
    omp_set_num_threads(thread_count);
    #endif

    off_t file_size = -1;

    if (optind < argc) {
        const string filename = argv[optind];
        variantFile.open(filename);
        file_size = get_file_size(filename.c_str());
    }
    else {
        variantFile.open(std::cin);
    }

    if (!variantFile.is_open()) {
        cerr << "vcfwave: could not open " << (optind < argc ? argv[optind] : "standard input")
             << " as VCF (a bgzipped file needs its .tbi or .csi index)" << endl;
        return 1;
    }

    // parse the alignment parameters
    vector<string> p_str = split(paramString, ',');
    vector<int> p;
    p.reserve(p_str.size());
    for (const auto& s : p_str) { p.push_back(atoi(s.c_str())); }

    auto wfa_params = wavefront_aligner_attr_default;
    wfa_params.memory_mode = wavefront_memory_ultralow; // note this is overridden in Variant.cpp
    wfa_params.distance_metric = gap_affine_2p;
    wfa_params.affine2p_penalties.match = p[0];
    wfa_params.affine2p_penalties.mismatch = p[1];
    wfa_params.affine2p_penalties.gap_opening1 = p[2];
    wfa_params.affine2p_penalties.gap_extension1 = p[3];
    wfa_params.affine2p_penalties.gap_opening2 = p[4];
    wfa_params.affine2p_penalties.gap_extension2 = p[5];
    wfa_params.alignment_scope = compute_alignment;

    setInfoHeader(variantFile, "TYPE", "Number=A,Type=String,Description=\"The type of allele, either snp, mnp, ins, del, or complex.\">");
    setInfoHeader(variantFile, "LEN", "Number=A,Type=Integer,Description=\"allele length\">");
    setInfoHeader(variantFile, parseFlag, "Number=1,Type=String,Description=\"Decomposed from a complex record using vcflib vcfwave and alignment with WFA2-lib.\">");
    setInfoHeader(variantFile, "INV", "Number=1,Type=String,Description=\"Inversion detected\">");
    cout << variantFile.header << endl;

    double amount = 0.0, prev_amount = 0.0;
    uint64_t start = get_timestamp();

    if (!quiet)
        cerr << "vcfwave " << VCFLIB_VERSION << " processing..." << endl;

    // Decompose one record and write the resulting VCF lines to `out`.
    // Records that need no realignment are written unchanged. All
    // configuration is captured by reference and only read; `var` and `out`
    // are per-call, so this is safe to run concurrently on distinct records.
    const auto exceeds_max_length = [&](const Variant& var) {
        size_t longest = var.ref.size();
        for (const auto& allele: var.alt) {
            longest = max(longest, allele.length());
        }
        const size_t max_length = maxLength;
        return max_length && longest > max_length;
    };

    auto process_record = [&](WfaVariant& var, ostream& out) {

        // we can't decompose *1* bp events, these are already in simplest-form whether SNPs or indels
        // we also don't handle anything larger than maxLength bp
        size_t max_allele_length = 0;
        for (const auto& allele: var.alt) {
          if (debug) cerr << allele << ":" << allele.length() << "," << max_allele_length << endl;
          max_allele_length = max(max_allele_length, allele.length());
        }

        if (exceeds_max_length(var) || max_allele_length == 1 || (var.alt.size() == 1 && var.ref.size() == 1)) {
            out << var << endl;
            return;
        }

        map<string, pair<vector<VariantAllele>, bool> > varAlleles =
           var.wfa_parsedAlternates(includePreviousBaseForIndels, useMNPs,
                                false, // bool useEntropy = false,
                                "",    // string flankingRefLeft = "",
                                "",    // string flankingRefRight = "",
                                &wfa_params,
                                inv_sketch_kmer,
                                min_inv_len,
                                wfa_thread_count, // cores per WFA alignment (-w); parallelism is mainly across records
                                debug,  // bool debug=false
                                &chainOptions);

        if (nextGen) {
            // The following section post-process the results of wavefront and
            // updates AC, AF and genotype values
            struct trackinfo {
                string ref1, algn;
                size_t pos1 = 0;
                vector<int> allele_numbers;
                int relpos;
                int AC=-1,AN=-1;
                double AF=-1;
                size_t AT_index = 0;
                int size = -99;
                size_t sources = 1;
                bool is_inv = false;
                string type;
                string origin;
                RecGenotypes genotypes;
            };
            map<pair<size_t, string>, trackinfo> unique;

            static const vector<string> no_values;
            const auto info_values = [&](const string& key) -> const vector<string>& {
                const auto it = var.info.find(key);
                return it == var.info.end() ? no_values : it->second;
            };
            const auto& AC_values = info_values("AC");
            const auto& AF_values = info_values("AF");
            const auto& AT_values = info_values("AT");
            const auto& AN_values = info_values("AN");
            const int AN = AN_values.empty() ? -1 : parseCount(AN_values.front());
            const auto add_counts = [](auto a, auto b) {
                return a < 0 || b < 0 ? max(a, b) : a + b;
            };

            // Unpack wavefront results and set values for each unique allele
            size_t altOrdinal = 0;
            for (const auto& [alt0, wfvalue] : varAlleles) {
                ++altOrdinal;
                bool is_inv = wfvalue.second;
                long leftmostAnchor = var.position;
                for (const auto& wfmatch: wfvalue.first) {
                    if (wfmatch.ref != wfmatch.alt) {
                        const Primitive unshifted{wfmatch.position, wfmatch.ref, wfmatch.alt};
                        const auto primitive = is_inv
                            ? unshifted
                            : leftAligned(unshifted, var.ref, var.position, leftmostAnchor);
                        leftmostAnchor = wfmatch.position + wfmatch.ref.size();
                        const auto& ref = primitive.ref;
                        const auto& aligned = primitive.alt;
                        const auto wfpos = primitive.position;
                        int AC = -1;
                        double AF = -1;
                        size_t AT_index = 0;
                        // An ALT string listed more than once is one allele with
                        // several allele numbers. AC/AF are Number=A, AN is
                        // Number=1, and AT is Number=R with REF at index 0.
                        vector<int> allele_numbers;
                        for (size_t alt_index = 0; alt_index < var.alt.size(); ++alt_index) {
                            if (var.alt[alt_index] == alt0) {
                                allele_numbers.push_back(alt_index + 1);
                                if (AC_values.size() > alt_index) {
                                    AC = add_counts(AC, parseCount(AC_values[alt_index]));
                                }
                                if (AF_values.size() > alt_index) {
                                    AF = add_counts(AF, parseFraction(AF_values[alt_index]));
                                }
                                if (AT_values.size() > alt_index + 1) {
                                    AT_index = alt_index + 1;
                                }
                            }
                        }
                        if (allele_numbers.empty()) {
                            throw std::runtime_error("Unexpected value error for allele (inv="+to_string(is_inv)+ " " + alt0 + ")");
                        }

                        auto& u = unique[{altOrdinal, to_string(wfpos) + ":" + ref + "/" + aligned}];
                        u.ref1 = ref;
                        u.algn = aligned;
                        u.pos1 = wfpos;
                        u.allele_numbers = allele_numbers;
                        u.sources = allele_numbers.size();
                        u.relpos = wfpos - var.position;
                        u.AC = AC;
                        u.AF = AF;
                        u.AN = AN;
                        u.AT_index = AT_index;
                        u.is_inv = is_inv;
                    }
                }
            }
            // Collect genotypes for every allele from the main record. This code is
            // effectively mirrored in Python in realign.py:
            RecGenotypes genotypes;
            vector<string> separators;
            genotypes.reserve(var.sampleNames.size());
            separators.reserve(var.sampleNames.size());
            for (const auto& sname: var.sampleNames) {
                string genotype = ".";
                const auto sample = var.samples.find(sname);
                if (sample != var.samples.end()) {
                    const auto field = sample->second.find("GT");
                    if (field != sample->second.end() && !field->second.empty()) {
                        genotype = field->second.front();
                    }
                }
                auto parsed = parseGenotype(genotype);
                genotypes.push_back(std::move(parsed.alleles));
                separators.push_back(std::move(parsed.separators));
            }
            // Each primitive starts from the all-reference genotypes and gains
            // the haplotypes of every ALT that produced it.
            vector<vector<pair<size_t, size_t> > > haplotypesOfAlt(var.alt.size());
            RecGenotypes referenceGenotypes = genotypes;
            for (size_t s = 0; s < genotypes.size(); ++s) {
                for (size_t k = 0; k < genotypes[s].size(); ++k) {
                    const int g = genotypes[s][k];
                    if (g >= 1 && static_cast<size_t>(g) <= var.alt.size()) haplotypesOfAlt[g - 1].emplace_back(s, k);
                    if (g != ALLELE_NULL2) referenceGenotypes[s][k] = 0;
                }
            }
            const auto mark_carriers = [&](RecGenotypes& target, const vector<int>& allele_numbers) {
                for (const int n : allele_numbers) {
                    for (const auto& [s, k] : haplotypesOfAlt[n - 1]) target[s][k] = 1;
                }
            };

            // Merge records that describe the exact same variant (in
            // earlier jargon a 'primitive allele') in a new dict named
            // variants and adjust AC, AF and genotypes:
            map<tuple<size_t, string, string, bool>, trackinfo> track_variants;
            for (auto& [_,v] : unique) {
                const auto ntag = make_tuple(v.pos1, v.ref1, v.algn, v.is_inv);
                const auto existing = track_variants.find(ntag);
                if (existing == track_variants.end()) {
                    v.genotypes = referenceGenotypes;
                    mark_carriers(v.genotypes, v.allele_numbers);
                    track_variants.emplace(ntag, std::move(v));
                } else {
                    auto& merged = existing->second;
                    merged.sources += v.sources;
                    merged.AC = add_counts(merged.AC, v.AC);
                    merged.AF = add_counts(merged.AF, v.AF);
                    mark_carriers(merged.genotypes, v.allele_numbers);
                }
            }
            unique.clear();
            // The following section updates the INFO TYPE and INV field:
            // Adjust TYPE field to set snp/mnp/ins/del
            for (auto& [_,v] : track_variants) {
                auto ref_len = v.ref1.length();
                auto aln_len = v.algn.length();
                string type;
                auto size = -99;
                const auto& shorter = aln_len < ref_len ? v.algn : v.ref1;
                const auto& longer = aln_len < ref_len ? v.ref1 : v.algn;
                const bool anchored = longer.compare(0, shorter.size(), shorter) == 0
                    || longer.compare(longer.size() - shorter.size(), shorter.size(), shorter) == 0;
                if (aln_len != ref_len && !anchored) {
                    type = "complex";
                    size = longer.size() - shorter.size();
                }
                else if (aln_len < ref_len) {
                    type = "del";
                    size = ref_len - aln_len;
                }
                else if (aln_len > ref_len) {
                    type = "ins";
                    size = aln_len - ref_len;
                }
                else if (aln_len == ref_len) {
                    if (ref_len == 1)
                        type = "snp";
                    else
                        type = "mnp";
                    size = aln_len;
                }

                v.type = type;
                v.size = size;
                v.origin = var.sequenceName+":"+to_string(var.position);
            }
            // A haplotype that carries a deletion or complex replacement has no
            // call for the SNPs and MNPs that overlap the replaced bases.
            // track_variants is ordered by position, so each deletion only
            // visits the substitutions that can reach its replaced bases.
            size_t max_substitution = 0;
            for (const auto& [_,v]: track_variants) {
                if (v.type == "snp" || v.type == "mnp") max_substitution = std::max(max_substitution, (size_t) v.size);
            }
            for (const auto& [_,del]: track_variants) {
                if (del.type == "del" || del.type == "complex") {
                    const auto& r = del.ref1;
                    const auto& a = del.algn;
                    size_t prefix = 0;
                    while (prefix < r.size() && prefix < a.size() && r[prefix] == a[prefix]) ++prefix;
                    size_t suffix = 0;
                    while (suffix < r.size() - prefix && suffix < a.size() - prefix
                           && r[r.size() - 1 - suffix] == a[a.size() - 1 - suffix]) ++suffix;
                    const auto del_start = del.pos1 + prefix;
                    const auto del_end = del.pos1 + r.size() - suffix;
                    const size_t first = del_start > max_substitution ? del_start - max_substitution : 0;
                    for (auto it = track_variants.lower_bound(make_tuple(first, string(), string(), false));
                         it != track_variants.end() && it->second.pos1 < del_end; ++it) {
                        auto& other = it->second;
                        const bool substitution = other.type == "snp" || other.type == "mnp";
                        if (substitution && other.pos1 < del_end && other.pos1 + other.size > del_start) {
                            for (size_t s = 0; s < other.genotypes.size(); ++s) {
                                for (size_t k = 0; k < other.genotypes[s].size(); ++k) {
                                    if (del.genotypes[s][k] == 1) other.genotypes[s][k] = ALLELE_NULL2;
                                }
                            }
                        }
                    }
                }
            }
            // AT holds a path per allele, tens of kb each in a pangenome
            // VCF, and most output records drop it.
            map<string, vector<string> > info_without_AT;
            for (const auto& [key, values]: var.info) {
                if (key != "AT") info_without_AT.emplace(key, values);
            }
            vector<string> keys_without_AT = var.infoOrderedKeys;
            keys_without_AT.erase(remove(keys_without_AT.begin(), keys_without_AT.end(), "AT"), keys_without_AT.end());

            // The following section outputs all tracked alleles one by one:
            int ct = 0;
            for (const auto& [_,v]: track_variants) {
                ct++;
                Variant newvar;
                newvar.sequenceName = var.sequenceName;
                newvar.position = v.pos1;

                // inversions are not realigned anymore, so they can't generate multiple entries
                newvar.id = v.is_inv ? var.id : var.id + "_" + to_string(ct);

                newvar.ref = v.ref1;
                newvar.alt.push_back(v.algn);
                newvar.quality = var.quality;
                newvar.filter = var.filter;
                const bool keepsAT = (keepAT || v.is_inv) && v.sources == 1 && v.AT_index > 0 && !AT_values[v.AT_index].empty();
                newvar.info = info_without_AT;
                newvar.infoFlags = var.infoFlags;
                newvar.infoOrderedKeys = keepsAT ? var.infoOrderedKeys : keys_without_AT;

                vector<string> TYPE{ v.type };
                if (v.AC > -1) {
                    newvar.info["AC"] = vector<string>{ to_string(v.AC) };
                }
                if (v.AF > -1) {
                    newvar.info["AF"] = vector<string>{ to_string(v.AF) };
                }
                if (v.AN > -1) {
                    newvar.info["AN"] = vector<string>{ to_string(v.AN) };
                }
                // AT names one ALT's path, so it is dropped when several ALTs share the allele
                if (keepsAT) {
                    newvar.info["AT"] = vector<string>{ AT_values[0], AT_values[v.AT_index] };
                }

                // Inversions are not decomposed anymore, so there is no need to specify the ORIGIN
                if (!v.is_inv) {
                    vector<string> ORIGIN{ v.origin };
                    newvar.info[parseFlag] = ORIGIN;
                }
                newvar.info["TYPE"] = TYPE;
                newvar.info["LEN"] = vector<string>{to_string(v.size)};

                // Emit INV=YES if the variant is an inversion
                if (v.is_inv) {
                    newvar.info["INV"] = vector<string>{"YES"};
                }

                // set the output order of the new INFO fields:
                for (const auto& key: {parseFlag, string("LEN"), string("INV"), string("TYPE")}) {
                    auto& keys = newvar.infoOrderedKeys;
                    if (find(keys.begin(), keys.end(), key) == keys.end()) {
                        keys.push_back(key);
                    }
                }

                // Instead of the full FORMAT we print only the genotypes
                out << newvar;
                if (!v.genotypes.empty()) out << "\tGT";
                for (size_t s = 0; s < v.genotypes.size(); ++s) {
                    out << "\t";
                    const auto& gts = v.genotypes[s];
                    for (size_t k = 0; k < gts.size(); ++k) {
                        if (k > 0) out << separators[s][k - 1];
                        if (gts[k] == ALLELE_NULL2)
                            out << '.';
                        else
                            out << gts[k];
                    }
                }
                out << endl;
            }
        }
        else {
            // Legacy path: not reachable from the CLI (nextGen is always on) and
            // NOT compatible with the ordered parallel driver, since reduceAlleles
            // writes to cout directly. Kept only so the call site still compiles.
            var.reduceAlleles(
                varAlleles,
                variantFile,
                var,
                parseFlag,
                keepInfo,
                keepGeno,
                debug);
        }
    }; // end process_record lambda

    // Records are independent, but reading mutates the shared file stream and
    // output keeps input order. The main thread reads records into a window
    // and writes them from its front as they finish; workers decompose the
    // rest of the window meanwhile, so one slow record does not idle the
    // other threads.
    //
    // held_bytes counts the input line of each record in the window until it
    // is decomposed, then its output until it is written. The main thread
    // reads a record only while held_bytes is below window_bytes, or when the
    // window is empty. A worker starts a record only while held_bytes is below
    // window_bytes, or when the record is the oldest in the window: that one is
    // always started, so output keeps moving. held_bytes can therefore exceed
    // window_bytes by one input line plus the output of the records being
    // decomposed, at most one per thread. Not counted: the records at the
    // position being read, which enter the window together once the next
    // position starts, and the memory used during decomposition (the parsed
    // record and its alignments).
    const size_t nthreads = max(1, thread_count);
    size_t window_bytes = 64 << 20;
    if (const char* bytes = getenv("VCFWAVE_WINDOW_BYTES")) {
        window_bytes = max(1L, atol(bytes));
    }
    const size_t window_records = nthreads * 1024;

    // IDs of records on the current contig whose variation is written, either
    // decomposed or by an ancestor; their nested records (LV>0, PS = parent ID) are
    // dropped. A nested record lies within its parent, so a parent is
    // forgotten once the input has passed its end.
    unordered_map<string, long> covering_snarls;
    multimap<long, string> covering_ends;
    string covering_contig;
    size_t nested_skipped = 0;

    const auto covered_by_parent = [&](const RecordOutline& v) {
        if (v.contig != covering_contig) {
            covering_snarls.clear();
            covering_ends.clear();
            covering_contig = v.contig;
        }
        while (!covering_ends.empty() && covering_ends.begin()->first < v.position) {
            const auto [end, id] = *covering_ends.begin();
            const auto snarl = covering_snarls.find(id);
            if (snarl != covering_snarls.end() && snarl->second <= end) {
                covering_snarls.erase(snarl);
            }
            covering_ends.erase(covering_ends.begin());
        }
        const bool covered = !keepNested && v.level > 0 && v.has_parent && v.parent != "." && covering_snarls.count(v.parent);
        if (!keepNested && v.id != ".") {
            const long end = v.position + (long)v.ref_length - 1;
            auto& known_end = covering_snarls[v.id];
            known_end = max(known_end, end);
            covering_ends.emplace(end, v.id);
        }
        return covered;
    };

    // Variant::parse exits on these, so the main thread parses such a record
    // itself once the records before it are written.
    const auto malformed = [&](const RecordOutline& v) {
        return v.fields < 7 || (variantFile.parseSamples && v.fields > 8 && v.fields - 9 != variantFile.sampleNames.size());
    };

    struct Job {
        string line;
        size_t bytes;
        string output;
        string error;
        bool done = false;
    };
    deque<Job> window;
    deque<Job*> pending;
    size_t held_bytes = 0;
    bool reading = true;
    bool failed = false;
    mutex window_mutex;
    condition_variable work_available, window_changed;

    // Each thread parses into one record of its own, which keeps the sample
    // maps allocated from one record to the next.
    const auto decompose = [&](Job& job, WfaVariant& record) {
        // Exceptions must not escape a thread; the main thread reports them in input order.
        try {
            record.parse(job.line, variantFile.parseSamples);
            if (record.format.empty()) record.samples.clear();
            string().swap(job.line);
            ostringstream oss;
            process_record(record, oss);
            job.output = oss.str();
        } catch (const std::exception& e) {
            job.error = e.what();
        }
    };

    // Called with window_mutex held: the job now holds its output, not its input.
    const auto finish = [&](Job& job) {
        held_bytes -= job.bytes;
        job.bytes = job.output.size();
        held_bytes += job.bytes;
        job.done = true;
    };

    vector<thread> workers;
    for (size_t i = 0; nthreads > 1 && i < nthreads; ++i) {
        workers.emplace_back([&] {
            WfaVariant record(variantFile);
            unique_lock<mutex> lock(window_mutex);
            while (reading || !pending.empty()) {
                if (pending.empty() || (held_bytes >= window_bytes && pending.front() != &window.front())) {
                    work_available.wait(lock);
                } else {
                    Job& job = *pending.front();
                    pending.pop_front();
                    lock.unlock();
                    decompose(job, record);
                    lock.lock();
                    const bool was_full = held_bytes >= window_bytes;
                    finish(job);
                    window_changed.notify_one();
                    if (was_full && held_bytes < window_bytes) work_available.notify_all();
                }
            }
        });
    }

    // Records at one position are decided together, because a nested record
    // can come before its parent there; parents are decided first, and the
    // records kept are queued in input order.
    vector<pair<string, RecordOutline> > site;
    const auto flush_site = [&]() {
        vector<size_t> order(site.size());
        iota(order.begin(), order.end(), 0);
        stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return site[a].second.level < site[b].second.level; });
        vector<bool> covered(site.size(), false);
        for (const size_t i : order) covered[i] = covered_by_parent(site[i].second);
        vector<string> kept;
        for (size_t i = 0; i < site.size(); ++i) {
            if (covered[i]) {
                ++nested_skipped;
            } else {
                kept.push_back(std::move(site[i].first));
            }
        }
        site.clear();
        return kept;
    };

    WfaVariant inline_record(variantFile);
    size_t records_read = 0;
    string broken_line;
    bool broken = false;
    bool eof = false;
    unique_lock<mutex> lock(window_mutex);
    while (!failed && (!eof || !window.empty())) {
        if (!window.empty() && window.front().done) {
            const string output = std::move(window.front().output);
            const string error = std::move(window.front().error);
            const bool was_full = held_bytes >= window_bytes;
            held_bytes -= window.front().bytes;
            window.pop_front();
            // Workers held back by window_bytes may now start the new oldest
            // record, or any record if there is room.
            if (was_full && !pending.empty()) work_available.notify_all();
            lock.unlock();
            if (error.empty()) {
                cout << output;
            } else {
                cerr << "vcfwave: error decomposing record: " << error << endl;
                failed = true;
            }
            lock.lock();
        } else if (!eof && (window.empty() || (held_bytes < window_bytes && window.size() < window_records))) {
            lock.unlock();
            string line;
            eof = !variantFile.getNextLine(line);
            const RecordOutline outline = eof ? RecordOutline() : outlineOf(line);
            if (!eof && malformed(outline)) {
                broken_line = line;
                broken = true;
                eof = true;
            }
            const bool new_site = !site.empty()
                && (eof || outline.contig != site.front().second.contig || outline.position != site.front().second.position);
            vector<string> ready = new_site ? flush_site() : vector<string>();
            if (!eof) site.emplace_back(std::move(line), outline);
            if (!quiet && file_size >= 0 && ++records_read % 64 == 0) {
                off_t pos = variantFile.file_pos();
                if (pos >= 0) {
                    amount = (double)pos/(double)file_size;
                    if (amount > prev_amount+0.003) {
                        prev_amount = amount;
                        print_progress(amount*100, start);
                    }
                }
            }
            lock.lock();
            for (auto& kept : ready) {
                const size_t bytes = kept.size();
                window.push_back(Job{std::move(kept), bytes});
                held_bytes += bytes;
                if (workers.empty()) {
                    decompose(window.back(), inline_record);
                    finish(window.back());
                } else {
                    pending.push_back(&window.back());
                    work_available.notify_one();
                }
            }
        } else {
            window_changed.wait(lock);
        }
    }
    reading = false;
    pending.clear();
    lock.unlock();
    work_available.notify_all();
    for (auto& worker: workers) worker.join();
    if (failed) exit(1);
    if (broken) {
        WfaVariant record(variantFile);
        record.parse(broken_line, variantFile.parseSamples);
    }

    if (!quiet) {
        cerr << endl;
        if (nested_skipped) {
            cerr << "vcfwave: dropped " << nested_skipped << " nested records covered by their parent" << endl;
        }
    }

    return 0;
}
