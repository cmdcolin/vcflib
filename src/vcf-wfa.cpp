/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2024= Erik Garrison
    Copyright © 2020-2024 Pjotr Prins

    This software is published under the MIT License. See the LICENSE file.
*/

#include "Variant.h"
#include "vcf-wfa.h"

#include "convert.h"

#include "cigar.hpp"
#include "join.h"
#include "rkmh.hpp"

#include <chrono>
#include <climits>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <unordered_map>


namespace vcflib {

namespace {

struct AlignerDeleter {
    void operator()(wavefront_aligner_t* aligner) const { wavefront_aligner_delete(aligner); }
};

using Aligner = std::unique_ptr<wavefront_aligner_t, AlignerDeleter>;

Aligner newAligner(wavefront_aligner_attr_t attributes, int threads) {
    Aligner aligner(wavefront_aligner_new(&attributes));
    wavefront_aligner_set_max_num_threads(aligner.get(), threads);
    wavefront_aligner_set_heuristic_none(aligner.get());
    wavefront_aligner_set_alignment_end_to_end(aligner.get());
    return aligner;
}


struct BoundedAlignment {
    bool finished = false;
    string cigar;
    int score = 0;
};

void reportTiming(const char* what, long position, size_t refLength, size_t altLength,
                  std::chrono::steady_clock::time_point start, int score) {
    if (getenv("VCFWAVE_TIMING")) {
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        static mutex timingMutex;
        const lock_guard<mutex> lock(timingMutex);
        cerr << "TIMING\t" << what << "\t" << position << "\t" << refLength << "\t" << altLength
             << "\t" << seconds << "\t" << score << endl;
    }
}

// End-to-end alignment that stops once the score passes maxScore (0 = no limit).
BoundedAlignment boundedAlign(const wavefront_aligner_attr_t& attributes, int threads, int maxScore,
                              const char* pattern, size_t patternLength,
                              const char* text, size_t textLength) {
    BoundedAlignment result;
    if (patternLength == 0 || textLength == 0) {
        result.finished = true;
        result.cigar = string(patternLength, 'D') + string(textLength, 'I');
    } else {
        auto wfp = attributes;
        wfp.memory_mode = max(patternLength, textLength) > 1000 ? wavefront_memory_ultralow : wavefront_memory_high;
        const auto owned = newAligner(wfp, threads);
        const auto aligner = owned.get();
        wavefront_aligner_set_max_alignment_steps(aligner, maxScore > 0 ? maxScore : INT_MAX);
        const int status = wavefront_align(aligner, pattern, patternLength, text, textLength);
        if (status == WF_STATUS_ALG_COMPLETED) {
            result.finished = true;
            result.score = -aligner->cigar->score;
            result.cigar = string(aligner->cigar->operations + aligner->cigar->begin_offset,
                                  aligner->cigar->end_offset - aligner->cigar->begin_offset);
        }
    }
    return result;
}

// Score limit for aligning two sequences: the cost of one gap covering their
// length difference, plus the allowance for everything else (0 = no limit).
int scoreLimit(const wavefront_aligner_attr_t& attributes, size_t firstLength, size_t secondLength, int allowance) {
    const auto& p = attributes.affine2p_penalties;
    // WFA2 rescales penalties when the match score is negative (Eizenga's formula)
    const long scale = p.match < 0 ? 2 : 1;
    const long match = min(p.match, 0);
    const long difference = firstLength > secondLength ? firstLength - secondLength : secondLength - firstLength;
    const long gap = difference == 0 ? 0 : min(scale * p.gap_opening1 + difference * (scale * p.gap_extension1 - match),
                                               scale * p.gap_opening2 + difference * (scale * p.gap_extension2 - match));
    return allowance > 0 ? static_cast<int>(min<long>(gap + scale * allowance, INT_MAX - 1)) : 0;
}

unordered_map<uint64_t, size_t> positionsOfUniqueKmers(const string& sequence, int k) {
    const uint64_t mask = (1ULL << (2 * k)) - 1;
    unordered_map<uint64_t, size_t> positions;
    unordered_map<uint64_t, bool> repeated;
    uint64_t kmer = 0;
    int valid = 0;
    for (size_t i = 0; i < sequence.size(); ++i) {
        const char c = sequence[i];
        const int code = c == 'A' || c == 'a' ? 0 : c == 'C' || c == 'c' ? 1
            : c == 'G' || c == 'g' ? 2 : c == 'T' || c == 't' ? 3 : -1;
        valid = code < 0 ? 0 : valid + 1;
        kmer = ((kmer << 2) | (code < 0 ? 0 : code)) & mask;
        if (valid >= k) {
            const auto [it, inserted] = positions.emplace(kmer, i + 1 - k);
            if (!inserted) repeated[kmer] = true;
        }
    }
    for (const auto& [kmer, _] : repeated) positions.erase(kmer);
    return positions;
}

vector<pair<size_t, size_t> > colinearAnchors(const string& ref, const string& alt) {
    const int k = 23;
    vector<pair<size_t, size_t> > anchors;
    if (ref.size() >= static_cast<size_t>(k) && alt.size() >= static_cast<size_t>(k)) {
        const auto inRef = positionsOfUniqueKmers(ref, k);
        for (const auto& [kmer, altPos] : positionsOfUniqueKmers(alt, k)) {
            const auto found = inRef.find(kmer);
            if (found != inRef.end()) anchors.emplace_back(found->second, altPos);
        }
        sort(anchors.begin(), anchors.end());
    }
    vector<size_t> tails;
    vector<long> previous(anchors.size(), -1);
    for (size_t i = 0; i < anchors.size(); ++i) {
        const auto slot = lower_bound(tails.begin(), tails.end(), anchors[i].second,
                                      [&](size_t a, size_t value) { return anchors[a].second < value; });
        if (slot != tails.begin()) previous[i] = *(slot - 1);
        if (slot == tails.end()) tails.push_back(i);
        else *slot = i;
    }
    vector<pair<size_t, size_t> > chain;
    for (long i = tails.empty() ? -1 : tails.back(); i >= 0; i = previous[i]) chain.push_back(anchors[i]);
    reverse(chain.begin(), chain.end());
    return chain;
}

string trimmedEdits(const string& cigar, const string& ref, const string& alt,
                    const affine2p_penalties_t& penalties);

// An alignment of two sequences whose length difference is at least
// lopsidedDifference and larger than the shorter one is mostly one gap. Its
// score limit grows with that gap, so the alignment runs for minutes before it
// fails the limit. Such a pair is aligned piecewise straight away, and a
// stretch between anchors this lopsided is written as a replacement, the way
// a stretch that fails the limit is.
const size_t lopsidedDifference = 50000;
bool lopsided(size_t first, size_t second) {
    const size_t shorter = min(first, second);
    const size_t difference = max(first, second) - shorter;
    return difference >= lopsidedDifference && difference > shorter;
}

string anchoredCigar(const string& ref, const string& alt,
                     const wavefront_aligner_attr_t& attributes, int threads, int allowance) {
    string cigar;
    size_t refpos = 0;
    size_t altpos = 0;
    const auto alignStretch = [&](size_t refEnd, size_t altEnd) {
        const size_t deleted = refEnd - refpos;
        const size_t inserted = altEnd - altpos;
        if (lopsided(deleted, inserted)) {
            cigar += string(deleted, 'D') + string(inserted, 'I');
            return;
        }
        const auto stretch = boundedAlign(attributes, threads, scoreLimit(attributes, deleted, inserted, allowance),
                                          ref.c_str() + refpos, deleted, alt.c_str() + altpos, inserted);
        cigar += stretch.finished ? stretch.cigar : string(deleted, 'D') + string(inserted, 'I');
    };
    for (const auto& [anchorRef, anchorAlt] : colinearAnchors(ref, alt)) {
        if (anchorRef >= refpos && anchorAlt >= altpos) {
            alignStretch(anchorRef, anchorAlt);
            cigar += ref[anchorRef] == alt[anchorAlt] ? 'M' : 'X';
            refpos = anchorRef + 1;
            altpos = anchorAlt + 1;
        }
    }
    alignStretch(ref.size(), alt.size());
    // A stretch written as one replacement can share bases with the allele at its ends.
    return trimmedEdits(cigar, ref, alt, attributes.affine2p_penalties);
}

string limitedCigar(const string& ref, const string& alt,
                    const wavefront_aligner_attr_t& attributes, int threads, int allowance,
                    const char* what, long position) {
    if (allowance > 0 && lopsided(ref.size(), alt.size())) {
        return anchoredCigar(ref, alt, attributes, threads, allowance);
    }
    const auto start = std::chrono::steady_clock::now();
    const auto direct = boundedAlign(attributes, threads, scoreLimit(attributes, ref.size(), alt.size(), allowance),
                                     ref.c_str(), ref.size(), alt.c_str(), alt.size());
    reportTiming(what, position, ref.size(), alt.size(), start, direct.finished ? direct.score : -1);
    return direct.finished ? direct.cigar : anchoredCigar(ref, alt, attributes, threads, allowance);
}

// Sorted sample of the k-mer hashes of a sequence, for a cheap similarity
// estimate: one in 16 by default, all of them with sampleMask 0.
vector<uint64_t> sampledKmers(const string& sequence, uint64_t sampleMask = 15) {
    const int k = 15;
    const uint64_t mask = (1ULL << (2 * k)) - 1;
    vector<uint64_t> sample;
    uint64_t kmer = 0;
    int valid = 0;
    for (const char c : sequence) {
        const int code = c == 'A' || c == 'a' ? 0 : c == 'C' || c == 'c' ? 1
            : c == 'G' || c == 'g' ? 2 : c == 'T' || c == 't' ? 3 : -1;
        valid = code < 0 ? 0 : valid + 1;
        kmer = ((kmer << 2) | (code < 0 ? 0 : code)) & mask;
        if (valid >= k) {
            uint64_t h = kmer * 0x9E3779B97F4A7C15ULL;
            h ^= h >> 29;
            if ((h & sampleMask) == 0) sample.push_back(h);
        }
    }
    sort(sample.begin(), sample.end());
    sample.erase(unique(sample.begin(), sample.end()), sample.end());
    return sample;
}

double sharedFraction(const vector<uint64_t>& a, const vector<uint64_t>& b) {
    size_t shared = 0;
    size_t i = 0;
    size_t j = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i] < b[j]) ++i;
        else if (b[j] < a[i]) ++j;
        else { ++shared; ++i; ++j; }
    }
    const size_t larger = max(a.size(), b.size());
    return larger ? static_cast<double>(shared) / larger : 0;
}

// Carries an alignment of a child allele to its parent allele over to REF.
// Both CIGARs are unpacked; D consumes the first sequence, I the second.
string composedCigar(const string& refToParent, const string& parentToChild,
                     const string& ref, const string& child) {
    string composed;
    composed.reserve(max(refToParent.size(), parentToChild.size()));
    size_t i = 0;
    size_t j = 0;
    size_t refpos = 0;
    size_t childpos = 0;
    while (i < refToParent.size() || j < parentToChild.size()) {
        if (j < parentToChild.size() && parentToChild[j] == 'I') {
            composed += 'I';
            ++childpos;
            ++j;
        } else if (i < refToParent.size() && refToParent[i] == 'D') {
            composed += 'D';
            ++refpos;
            ++i;
        } else {
            const bool hasRef = refToParent[i] != 'I';
            const bool hasChild = parentToChild[j] != 'D';
            if (hasRef && hasChild) {
                composed += ref[refpos] == child[childpos] ? 'M' : 'X';
                ++refpos;
                ++childpos;
            } else if (hasRef) {
                composed += 'D';
                ++refpos;
            } else if (hasChild) {
                composed += 'I';
                ++childpos;
            }
            ++i;
            ++j;
        }
    }
    return composed;
}

long cigarCost(const string& cigar, const affine2p_penalties_t& p);

// A composed alignment can pair a deleted stretch of REF with an inserted
// stretch of the allele that are in fact alike. Each such stretch of gaps is
// aligned again on its own, and kept if that costs no more.
string realignedGapBlocks(const string& cigar, const string& ref, const string& alt,
                          const wavefront_aligner_attr_t& attributes, int threads, int maxScore,
                          long position) {
    const size_t minSide = 8;
    const size_t sketchFrom = 2000;
    const double minShared = 0.2;
    string refined;
    refined.reserve(cigar.size());
    size_t refpos = 0;
    size_t altpos = 0;
    size_t i = 0;
    while (i < cigar.size()) {
        if (cigar[i] == 'I' || cigar[i] == 'D') {
            size_t end = i;
            size_t deleted = 0;
            size_t inserted = 0;
            while (end < cigar.size() && (cigar[end] == 'I' || cigar[end] == 'D')) {
                if (cigar[end] == 'D') ++deleted; else ++inserted;
                ++end;
            }
            const bool whole = deleted == ref.size() && inserted == alt.size();
            const bool alike = deleted >= minSide && inserted >= minSide && !whole
                && (max(deleted, inserted) < sketchFrom
                    || sharedFraction(sampledKmers(ref.substr(refpos, deleted)),
                                      sampledKmers(alt.substr(altpos, inserted))) >= minShared);
            if (alike) {
                const string gaps = string(deleted, 'D') + string(inserted, 'I');
                const string again = limitedCigar(ref.substr(refpos, deleted), alt.substr(altpos, inserted),
                                                  attributes, threads, maxScore, "block", position);
                refined += cigarCost(again, attributes.affine2p_penalties)
                        <= cigarCost(gaps, attributes.affine2p_penalties) ? again : gaps;
            } else {
                refined.append(deleted, 'D');
                refined.append(inserted, 'I');
            }
            refpos += deleted;
            altpos += inserted;
            i = end;
        } else {
            refined += cigar[i];
            ++refpos;
            ++altpos;
            ++i;
        }
    }
    return refined;
}

// Cost of an unpacked CIGAR under gap-affine 2-piece penalties; lower is better.
long cigarCost(const string& cigar, const affine2p_penalties_t& p) {
    long cost = 0;
    size_t i = 0;
    while (i < cigar.size()) {
        size_t end = i;
        while (end < cigar.size() && cigar[end] == cigar[i]) ++end;
        const long length = end - i;
        cost += cigar[i] == 'M' ? length * p.match
            : cigar[i] == 'X' ? length * p.mismatch
            : min(p.gap_opening1 + length * p.gap_extension1, p.gap_opening2 + length * p.gap_extension2);
        i = end;
    }
    return cost;
}

// Optimal alignment of two short sequences under gap-affine 2-piece
// penalties, as a CIGAR of M, X, D and I, costed as cigarCost does.
string exactShortCigar(const char* ref, size_t n, const char* alt, size_t m,
                       const affine2p_penalties_t& p) {
    const long INF = LONG_MAX / 4;
    const size_t w = m + 1;
    // States: 0 = last op M/X (or start), 1/2 = deletion piece 1/2, 3/4 = insertion piece 1/2.
    vector<long> cost[5];
    for (auto& c : cost) c.assign((n + 1) * w, INF);
    const long open[5] = {0, (long)p.gap_opening1 + p.gap_extension1, (long)p.gap_opening2 + p.gap_extension2,
                          (long)p.gap_opening1 + p.gap_extension1, (long)p.gap_opening2 + p.gap_extension2};
    const long extend[5] = {0, p.gap_extension1, p.gap_extension2, p.gap_extension1, p.gap_extension2};
    const auto best = [&](size_t i, size_t j) {
        long b = INF;
        for (int s = 0; s < 5; ++s) b = min(b, cost[s][i * w + j]);
        return b;
    };
    cost[0][0] = 0;
    for (size_t i = 0; i <= n; ++i) {
        for (size_t j = 0; j <= m; ++j) {
            const size_t at = i * w + j;
            if (i > 0 && j > 0) {
                const long b = best(i - 1, j - 1);
                if (b < INF) cost[0][at] = b + (ref[i - 1] == alt[j - 1] ? p.match : p.mismatch);
            }
            for (int s = 1; s <= 4; ++s) {
                const bool del = s <= 2;
                if (del ? i == 0 : j == 0) continue;
                const size_t from = del ? at - w : at - 1;
                long b = INF;
                for (int t = 0; t < 5; ++t) {
                    if (t != s && cost[t][from] < INF) b = min(b, cost[t][from] + open[s]);
                }
                if (cost[s][from] < INF) b = min(b, cost[s][from] + extend[s]);
                cost[s][at] = b;
            }
        }
    }
    string cigar;
    size_t i = n;
    size_t j = m;
    int state = 0;
    for (int s = 1; s < 5; ++s) {
        if (cost[s][n * w + m] < cost[state][n * w + m]) state = s;
    }
    while (i > 0 || j > 0) {
        const size_t at = i * w + j;
        if (state == 0) {
            cigar += ref[i - 1] == alt[j - 1] ? 'M' : 'X';
            const long b = cost[0][at] - (ref[i - 1] == alt[j - 1] ? p.match : p.mismatch);
            --i;
            --j;
            for (int t = 0; t < 5; ++t) {
                if (cost[t][i * w + j] == b) { state = t; break; }
            }
        } else {
            const bool del = state <= 2;
            cigar += del ? 'D' : 'I';
            const size_t from = del ? at - w : at - 1;
            if (del) --i; else --j;
            if (cost[state][from] < INF && cost[state][from] + extend[state] == cost[state][at]) {
                continue;
            }
            for (int t = 0; t < 5; ++t) {
                if (t != state && cost[t][from] < INF && cost[t][from] + open[state] == cost[state][at]) {
                    state = t;
                    break;
                }
            }
        }
    }
    reverse(cigar.begin(), cigar.end());
    return cigar;
}

// A composed alignment can leave short runs of edits that a direct
// alignment would not: REF AT against allele T as a mismatch and a deletion,
// REF A against allele AT as D A, I AT, or a deletion and insertion beside
// a mismatch. Each run of mismatches and gaps that holds a gap is aligned
// again on its own: exactly when both of its stretches are short, otherwise
// by matching the bases they share at either end (and an equal-length
// remainder base by base, where that is cheaper than gaps). The result
// replaces the run when it costs no more.
string trimmedEdits(const string& cigar, const string& ref, const string& alt,
                    const affine2p_penalties_t& penalties) {
    string trimmed;
    trimmed.reserve(cigar.size());
    size_t refpos = 0;
    size_t altpos = 0;
    size_t i = 0;
    while (i < cigar.size()) {
        if (cigar[i] == 'M') {
            trimmed += 'M';
            ++refpos;
            ++altpos;
            ++i;
            continue;
        }
        size_t end = i;
        size_t refLength = 0;
        size_t altLength = 0;
        bool hasGap = false;
        while (end < cigar.size() && cigar[end] != 'M') {
            if (cigar[end] != 'I') ++refLength;
            if (cigar[end] != 'D') ++altLength;
            hasGap = hasGap || cigar[end] != 'X';
            ++end;
        }
        const string run = cigar.substr(i, end - i);
        if (!hasGap) {
            trimmed += run;
        } else {
            size_t prefix = 0;
            while (prefix < refLength && prefix < altLength && ref[refpos + prefix] == alt[altpos + prefix]) {
                ++prefix;
            }
            size_t suffix = 0;
            while (suffix < refLength - prefix && suffix < altLength - prefix
                   && ref[refpos + refLength - 1 - suffix] == alt[altpos + altLength - 1 - suffix]) {
                ++suffix;
            }
            const size_t midRef = refLength - prefix - suffix;
            const size_t midAlt = altLength - prefix - suffix;
            string middle(midRef, 'D');
            middle.append(midAlt, 'I');
            if (midRef == midAlt) {
                string substituted;
                for (size_t k = 0; k < midRef; ++k) {
                    substituted += ref[refpos + prefix + k] == alt[altpos + prefix + k] ? 'M' : 'X';
                }
                if (cigarCost(substituted, penalties) <= cigarCost(middle, penalties)) {
                    middle = substituted;
                }
            }
            const size_t exactUpTo = 64;
            const string candidate = refLength <= exactUpTo && altLength <= exactUpTo
                ? exactShortCigar(ref.c_str() + refpos, refLength, alt.c_str() + altpos, altLength, penalties)
                : string(prefix, 'M') + middle + string(suffix, 'M');
            trimmed += cigarCost(candidate, penalties) <= cigarCost(run, penalties) ? candidate : run;
        }
        refpos += refLength;
        altpos += altLength;
        i = end;
    }
    return trimmed;
}

// A composed alignment can delete a stretch of REF and insert a similar
// stretch of the allele a little way off, as if the sequence had moved, when
// the allele in fact carries it in place. Each span from such a deletion to
// the insertion that balances it is aligned again, and kept if it costs less.
string realignedMoves(const string& cigar, const string& ref, const string& alt,
                      const wavefront_aligner_attr_t& attributes, int threads, long position) {
    const long minMove = 20;
    const size_t maxSpan = 20000;
    struct GapBlock {
        size_t begin, end, refpos, altpos, deleted, inserted;
        long net() const { return static_cast<long>(deleted) - static_cast<long>(inserted); }
    };
    vector<GapBlock> blocks;
    size_t refpos = 0;
    size_t altpos = 0;
    for (size_t i = 0; i < cigar.size();) {
        if (cigar[i] == 'I' || cigar[i] == 'D') {
            GapBlock block{i, i, refpos, altpos, 0, 0};
            while (block.end < cigar.size() && (cigar[block.end] == 'I' || cigar[block.end] == 'D')) {
                if (cigar[block.end] == 'D') ++block.deleted; else ++block.inserted;
                ++block.end;
            }
            refpos += block.deleted;
            altpos += block.inserted;
            blocks.push_back(block);
            i = block.end;
        } else {
            ++refpos;
            ++altpos;
            ++i;
        }
    }
    const auto sketch = [&](const GapBlock& block, bool deletion, uint64_t mask) {
        return deletion ? sampledKmers(ref.substr(block.refpos, block.deleted), mask)
                        : sampledKmers(alt.substr(block.altpos, block.inserted), mask);
    };
    const auto& penalties = attributes.affine2p_penalties;
    // WFA2 scores with Eizenga's rescaling when the match score is negative
    const auto wfaScore = [&](long cost, size_t refLength, size_t altLength) {
        return penalties.match < 0 ? 2 * cost - penalties.match * static_cast<long>(refLength + altLength) : cost;
    };
    string refined;
    size_t copied = 0;
    for (size_t a = 0; a < blocks.size(); ++a) {
        const auto& first = blocks[a];
        const long moved = labs(first.net());
        if (first.begin < copied || moved < minMove) continue;
        const bool firstDeletes = first.net() > 0;
        const vector<uint64_t> firstSketches[2] = {sketch(first, firstDeletes, 0), sketch(first, firstDeletes, 15)};
        long balance = 0;
        for (size_t b = a + 1; b < blocks.size(); ++b) {
            const auto& second = blocks[b];
            const size_t distance = second.refpos - (first.refpos + first.deleted);
            const size_t refEnd = second.refpos + second.deleted;
            const size_t altEnd = second.altpos + second.inserted;
            if (distance > static_cast<size_t>(4 * moved + 100)
                || refEnd - first.refpos > maxSpan || altEnd - first.altpos > maxSpan) {
                break;
            }
            balance += second.net();
            const long larger = max(moved, labs(balance));
            const bool balances = (first.net() > 0) != (balance > 0)
                && labs(balance) >= minMove
                && 2 * min(moved, labs(balance)) >= larger
                && distance <= static_cast<size_t>(2 * larger + 100)
                && sharedFraction(firstSketches[larger >= 2000], sketch(second, !firstDeletes, larger >= 2000 ? 15 : 0))
                    >= (larger >= 2000 ? 0.2 : 0.5);
            if (balances) {
                const size_t refLength = refEnd - first.refpos;
                const size_t altLength = altEnd - first.altpos;
                const long before = cigarCost(cigar.substr(first.begin, second.end - first.begin), penalties);
                const long limit = min<long>(wfaScore(before, refLength, altLength), INT_MAX - 1);
                const auto start = std::chrono::steady_clock::now();
                const auto after = boundedAlign(attributes, threads, static_cast<int>(limit),
                                                ref.c_str() + first.refpos, refLength, alt.c_str() + first.altpos, altLength);
                reportTiming("move", position, refLength, altLength, start, after.finished ? after.score : -1);
                if (after.finished && cigarCost(after.cigar, penalties) < before) {
                    refined.append(cigar, copied, first.begin - copied);
                    refined += after.cigar;
                    copied = second.end;
                    break;
                }
            }
        }
    }
    refined.append(cigar, copied, string::npos);
    return refined;
}

// Aligns every allele to REF, taking a shortcut through an allele that is
// already aligned when the two are alike: allele-to-allele alignments are
// cheap, and alignments of long alleles to REF are not.
vector<string> chainedCigars(const string& ref, const vector<string>& alts, const vector<bool>& skip,
                             const wavefront_aligner_attr_t& attributes, int threads,
                             const WfaChainOptions& options, long position) {
    vector<string> cigars(alts.size());
    vector<size_t> order;
    for (size_t a = 0; a < alts.size(); ++a) {
        if (!skip[a]) order.push_back(a);
    }
    const auto distanceFromRef = [&](size_t a) {
        return alts[a].size() > ref.size() ? alts[a].size() - ref.size() : ref.size() - alts[a].size();
    };
    stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return distanceFromRef(a) < distanceFromRef(b); });
    const auto refSketch = sampledKmers(ref);
    vector<vector<uint64_t> > sketches(alts.size());
    vector<size_t> aligned;
    for (const size_t a : order) {
        const auto& alt = alts[a];
        sketches[a] = sampledKmers(alt);
        // rough count of bases that differ: the length difference plus the unshared part
        const auto expectedDifference = [&](const string& other, const vector<uint64_t>& otherSketch) {
            const size_t lengthDifference = other.size() > alt.size() ? other.size() - alt.size() : alt.size() - other.size();
            return lengthDifference + (1 - sharedFraction(sketches[a], otherSketch)) * min(other.size(), alt.size());
        };
        double best = expectedDifference(ref, refSketch);
        long parent = -1;
        for (const size_t other : aligned) {
            // A lopsided pair has no cheap hop: aligning it end to end is what the
            // piecewise path in limitedCigar avoids, so such an allele aligns to REF.
            if (options.maxScore > 0 && lopsided(alts[other].size(), alt.size())) continue;
            const double difference = expectedDifference(alts[other], sketches[other]);
            if (difference < best) {
                best = difference;
                parent = other;
            }
        }
        bool done = false;
        if (parent >= 0) {
            const auto& via = alts[parent];
            const int limit = scoreLimit(attributes, via.size(), alt.size(), 400 + min(via.size(), alt.size()) / 8);
            const auto start = std::chrono::steady_clock::now();
            const auto hop = boundedAlign(attributes, threads, limit, via.c_str(), via.size(), alt.c_str(), alt.size());
            reportTiming(hop.finished ? "hop" : "hopfail", position, via.size(), alt.size(), start,
                         hop.finished ? hop.score : -1);
            if (hop.finished) {
                cigars[a] = trimmedEdits(
                    realignedMoves(realignedGapBlocks(composedCigar(cigars[parent], hop.cigar, ref, alt),
                                                      ref, alt, attributes, threads, options.maxScore, position),
                                   ref, alt, attributes, threads, position),
                    ref, alt, attributes.affine2p_penalties);
                done = true;
            }
        }
        if (!done) {
            cigars[a] = limitedCigar(ref, alt, attributes, threads, options.maxScore, "direct", position);
        }
        aligned.push_back(a);
    }
    return cigars;
}

}

// parsedAlternates returns a hash of 'ref' and a vector of alts. A
// single record may be split into multiple records with new
// 'refs'. In this function Smith-Waterman is used with padding on
// both sides of a ref and each alt. The SW method quadratic in nature
// and painful with long sequences. Recently WFA is introduced with
// runs in linear time.
//
// Returns map of [REF,ALTs] with attached VariantAllele records


map<string, pair<vector<VariantAllele>,bool> > WfaVariant::wfa_parsedAlternates(
    bool includePreviousBaseForIndels,
    bool useMNPs,
    bool useEntropy,
    string flankingRefLeft,
    string flankingRefRight,
    wavefront_aligner_attr_t* wfaParams,
    int invKmerLen,
    int invMinLen,
    int threads,
    bool debug,
    const WfaChainOptions* chainOptions) {

    // return type is a hash of allele containing a list of variants and a
    // boolean value signifying an inversion of the variant
    map<string, pair<vector<VariantAllele>,bool> > variantAlleles;

    if (isSymbolicSV()){
        // Don't ever align symbolic SVs. It just wrecks things.
        for (auto& f : this->flatAlternates()) {
            variantAlleles[f.first] = make_pair(f.second, false);
        }
        return variantAlleles;
    }
    // add the reference allele
    variantAlleles[ref].first.push_back(VariantAllele(ref, ref, position));

    // single SNP case, no ambiguity possible, no need to spend a lot of
    // compute aligning ref and alt fields
    if (alt.size() == 1 && ref.size() == 1 && alt.front().size() == 1) {
        variantAlleles[alt.front()].first.push_back(VariantAllele(ref, alt.front(), position));
        return variantAlleles;
    }

    const string& reference_M = ref;

    std::vector<rkmh::hash_t> ref_sketch_fwd;
    std::vector<rkmh::hash_t> ref_sketch_rev;
    if (invKmerLen && ref.size() >= invKmerLen
        && ref.size() >= invMinLen) {
        ref_sketch_fwd = rkmh::hash_sequence(
            ref.c_str(), ref.size(), invKmerLen, ref.size()-invKmerLen+1);
        string fer = reverse_complement(ref);
        ref_sketch_rev = rkmh::hash_sequence(
            fer.c_str(), fer.size(), invKmerLen, fer.size()-invKmerLen+1);

    }

    /*
    for (auto a: alt) { // iterate ALT strings
        // unsigned int referencePos;
        string& alternate = a;
        variantAlleles[alternate]; // create the slot
    }
    */

    const auto looksInverted = [&](const string& alternate) {
        bool inverted = false;
        if (invKmerLen && alternate.size() >= invKmerLen
            && alternate.size() >= invMinLen
            && ref.size() >= invKmerLen
            && ref.size() >= invMinLen
            && max(ref.size(), alternate.size()) > invMinLen) {
            auto alt_sketch = rkmh::hash_sequence(
                alternate.c_str(), alternate.size(), invKmerLen, alternate.size()-invKmerLen+1);
            inverted = rkmh::compare(alt_sketch, ref_sketch_fwd, invKmerLen)
                > rkmh::compare(alt_sketch, ref_sketch_rev, invKmerLen);
        }
        return inverted;
    };
    size_t longestAllele = ref.size();
    for (const auto& alternate: alt) longestAllele = max(longestAllele, alternate.size());
    const bool chained = chainOptions && chainOptions->minLength && alt.size() > 1
        && longestAllele >= chainOptions->minLength;
    vector<bool> inverted;
    for (const auto& alternate: alt) inverted.push_back(looksInverted(alternate));
    vector<string> chainCigars;
    if (chained) {
        chainCigars = chainedCigars(ref, alt, inverted, *wfaParams, threads, *chainOptions, position);
    }

    for (size_t altIndex = 0; altIndex < alt.size(); ++altIndex) { // a repeated ALT string is aligned once
        const auto& alternate = alt[altIndex];
        if (find(alt.begin(), alt.begin() + altIndex, alternate) != alt.begin() + altIndex) continue;
        pair<vector<VariantAllele>, bool>& _v = variantAlleles[alternate];
        const bool is_inv = inverted[altIndex];
        _v.second = is_inv;

        if (is_inv) {
            // Do not realign and just annotate that there is an inversion
            variantAlleles[alternate].first.push_back(VariantAllele(ref, alternate, position));
        } else {
            const string& alternateQuery_M = alternate;

            string cigar;
            vector<pair<int, char> > cigarData;

            /*
            * WFA2-lib
            */
            /*
            // the C++ WFA2-lib interface is not yet stable due to heuristic mode initialization issues
            WFAlignerGapAffine2Pieces aligner(19,39,3,81,1,WFAligner::Alignment,WFAligner::MemoryHigh);
            aligner.alignEnd2End(reference_M.c_str(), reference_M.size(), alternateQuery_M.c_str(), alternateQuery_M.size());
            cigar = aligner.getAlignmentCigar();
            */
            if (chained) {
                cigar = chainCigars[altIndex];
            } else {
                cigar = limitedCigar(reference_M, alternateQuery_M, *wfaParams, threads,
                                     chainOptions ? chainOptions->maxScore : 0, "plain", position);
            }
            if (cigar == "") {
                if (debug) {
                    cerr << "ERROR: stopped WF because there is no CIGAR!" << endl;
                }
                throw std::runtime_error("WFA returned no CIGAR at position " + std::to_string(position)
                                         + " for REF " + reference_M + " and ALT " + alternateQuery_M);
            }
            cigarData = splitUnpackedCigar(cigar);
            {
                // Every rewrite of a CIGAR keeps its lengths by construction; check it, so a
                // slip is an error and not wrong output. The sum does not depend on which of
                // I and D consumes REF.
                size_t both = 0, one = 0;
                for (const auto& op : cigarData) {
                    if (op.second == 'M' || op.second == 'X' || op.second == '=') both += op.first;
                    else one += op.first;
                }
                if (2 * both + one != reference_M.size() + alternateQuery_M.size()) {
                    throw std::runtime_error("alignment does not span the alleles at position " + std::to_string(position));
                }
            }

            if (debug)
                cerr << "biWF= " << position << ":" << cigar << "/" << joinCigar(cigarData) << ":" << reference_M << "," << alternateQuery_M << endl;

            if (cigarData.size() == 0) {
                throw std::runtime_error("empty CIGAR <" + cigar + "> at position " + std::to_string(position)
                                         + " for REF " + reference_M + " and ALT " + alternateQuery_M);
            }

            // now left align!
            //
            // TODO: currently broken! it seems to mess up our indel alleles (they become length 0 on ref or alt)
            //stablyLeftAlign(alternateQuery_M, reference_M, cigarData, 5, true);

            if (debug) {
                cigar = joinCigar(cigarData);
                cerr << position << ":" << cigar << ":" << reference_M << "," << alternateQuery_M << endl;
            }

            // Walk the CIGAR for one alternate and build up variantAlleles
            vector<VariantAllele> &variants = variantAlleles[alternate].first;
            int altpos = 0;
            int refpos = 0;

            for (auto e: cigarData) {
                int  mlen  = e.first;  // CIGAR matchlen
                char mtype = e.second; // CIGAR matchtype

                switch (mtype) {
                case 'I': // CIGAR INSERT
                {
                    auto allele = VariantAllele("",
                                                alternate.substr(altpos, mlen),
                                                refpos + position);
                    // inject insertion from allele
                    if (variants.size() && variants.back().is_pure_indel()) {
                        variants.back() = variants.back() + allele;
                    } else {
                        variants.push_back(allele);
                    }
                    altpos += mlen;
                }
                break;
                case 'D': // CIGAR DELETE
                {
                    auto allele = VariantAllele(ref.substr(refpos, mlen),
                                                "", refpos + position);
                    // inject deletion from ref
                    if (variants.size() && variants.back().is_pure_indel()) {
                        variants.back() = variants.back() + allele;
                    } else {
                        variants.push_back(allele);
                    }
                    refpos += mlen;
                }
                break;
                case 'M': // CIGAR match and variant
                case 'X':
                    variants.push_back(VariantAllele(ref.substr(refpos, mlen),
                                                    alternate.substr(altpos, mlen),
                                                    refpos + position));
                    refpos += mlen;
                    altpos += mlen;
                    break;
                case 'S': // S operations specify segments at the start
                        // and/or end of the query that do not appear in
                        // a local alignment
                    refpos += mlen;
                    altpos += mlen;
                    break;

                default: // Ignore N, H
                    cerr << "Hit unexpected CIGAR " << mtype << " in " << endl;
                    cerr << "pos: " << position << endl;
                    cerr << "cigar: " << cigar << endl;
                    cerr << "ref:   " << reference_M << endl;
                    cerr << "allele:" << alternateQuery_M << endl;
                    if (debug) exit(1);
                    break;
                } // switch mtype
            }
            if (includePreviousBaseForIndels) {
                const auto is_empty = [](const VariantAllele& a) { return a.ref.empty() && a.alt.empty(); };
                const auto is_block = [](const VariantAllele& a) { return a.ref.size() == a.alt.size(); };
                const auto absorb = [](VariantAllele& into, VariantAllele& from) {
                    into.ref += from.ref;
                    into.alt += from.alt;
                    from.ref.clear();
                    from.alt.clear();
                };
                for (size_t i = 0; i < variants.size(); ++i) {
                    auto& v = variants[i];
                    if (v.is_pure_indel()) {
                        size_t prev = i;
                        while (prev > 0 && is_empty(variants[prev-1])) --prev;
                        if (prev > 0) {
                            auto& before = variants[prev-1];
                            if (is_block(before)) {
                                shift_mid_right(before, v);
                            } else {
                                absorb(before, v);
                            }
                        } else {
                            size_t next = i+1;
                            while (next < variants.size() && is_empty(variants[next])) ++next;
                            if (next == variants.size()) {
                                throw std::runtime_error("no allele next to the indel at position " + std::to_string(position)
                                                         + " to take an anchor base from");
                            }
                            auto& after = variants[next];
                            if (is_block(after)) {
                                shift_mid_left(v, after);
                            } else {
                                absorb(v, after);
                            }
                        }
                    }
                }
            }
        }
    }

    return variantAlleles;
}

/*
@@ Post-process alleles to reduce the set and normalise counts.
 */

#define ALLELE_NULL -1

void Variant::reduceAlleles(
    map<string, pair<vector<VariantAllele>, bool> > varAlleles,
    VariantCallFile &variantFile,
    Variant var,
    const string& parseFlag,
    bool keepInfo,
    bool keepGeno,
    bool debug)
{
    set<VariantAllele> alleles;
    // collect unique alleles
    for (const auto& a: varAlleles) {
        for (const auto& va: a.second.first) {
            if (debug) cerr << a.first << " " << va << endl;
            alleles.insert(va); // only inserts first unique allele and ignores next ones
        }
    }

    int altcount = 0;
    for (const auto& a: alleles) {
        if (a.ref != a.alt) {
            ++altcount;
            if (debug) cerr << altcount << "$" << a << endl;
        }
    }

    if (altcount == 1 && var.alt.size() == 1 && var.alt.front().size() == 1) { // if biallelic SNP
        cout << var << endl;
        return;
    }

    // collect variant allele indexed membership
    map<VariantAllele, vector<int> > variantAlleleIndexes; // from serialized VariantAllele to indexes
    for (const auto& a: varAlleles) {
        int index = var.altAlleleIndexes[a.first] + 1; // make non-relative
        for (const auto& va: a.second.first) {
            variantAlleleIndexes[va].push_back(index);
        }
    }

    // VariantAllele tracks pos,ref,alt. We add these counters in alleleStuff:
    struct var_info_t {
        double freq = 0;
        int count = 0;
        int in_inv = 0;
        map<string, string> info;
    };
    map<VariantAllele, var_info_t> alleleStuff;

    for (const auto& a: var.alt) {
        const auto& varalleles = varAlleles[a].first;
        bool is_inv = varAlleles[a].second;
        for (const auto& va: varalleles) {
            alleleStuff[va].in_inv += is_inv;
        }
    }

    bool hasAf = false;
    if (var.info.find("AF") != var.info.end()) {
        hasAf = true;
        for (const auto& a : var.alt) {
            const vector<VariantAllele>& vars = varAlleles[a].first;
            for (const auto& va : vars) {
                double freq;
                try {
                    convert(var.info["AF"].at(var.altAlleleIndexes[a]), freq);
                    alleleStuff[va].freq += freq;
                } catch (...) {
                    cerr << "vcfallelicprimitives WARNING: AF does not have count == alts @ "
                         << var.sequenceName << ":" << var.position << endl;
                }
            }
        }
    }

    bool hasAc = false;
    if (var.info.find("AC") != var.info.end()) {
        hasAc = true;
        for (const auto& a: var.alt) {
            const auto& vars = varAlleles[a].first;
            for (const auto& va: vars) {
                int count;
                try {
                    convert(var.info["AC"].at(var.altAlleleIndexes[a]), count);
                    alleleStuff[va].count += count;
                } catch (...) {
                    cerr << "vcfallelicprimitives WARNING: AC does not have count == alts @ "
                         << var.sequenceName << ":" << var.position << endl;
                }
            }
        }
    }

    if (keepInfo) {
        for (const auto& infoit : var.info) {
            const string& key = infoit.first;
            for (const auto& alternate : var.alt) {
                const vector<VariantAllele>& vars = varAlleles[alternate].first;
                for (const auto& va : vars) {
                    string val;
                    vector<string>& vals = var.info[key];
                    if (vals.size() == var.alt.size()) { // allele count for info
                        val = vals.at(var.altAlleleIndexes[alternate]);
                    } else if (vals.size() == 1) { // site-wise count
                        val = vals.front();
                    } // don't handle other multiples... how would we do this without going crazy?
                    if (!val.empty()) {
                        alleleStuff[va].info[key] = val;
                    }
                }
            }
        }
    }

    /*
      if (keepGeno) {
      for (map<string, map<string, vector<string> > >::iterator sampleit = var.samples.begin();
      sampleit != var.samples.end(); ++sampleit) {
      string& sampleName = sampleit->first;
      map<string, vector<string> >& sampleValues = var.samples[sampleName];

      }
      }
    */

    // from old allele index to a new series across the unpacked positions
    map<int, map<long unsigned int, int> > unpackedAlleleIndexes;
    map<int, bool> unpackedAlleleInversions;

    map<long unsigned int, Variant> variants;
    int varidx = 0;
    for (set<VariantAllele>::iterator a = alleles.begin(); a != alleles.end(); ++a) {
        if (a->ref == a->alt) {
            // ref allele
            continue;
        }
        vector<int>& originalIndexes = variantAlleleIndexes[*a];
        string type;
        int len = 0;
        if (!a->ref.empty() && !a->alt.empty()
	        && a->ref.at(0) == a->alt.at(0)) { // well-behaved indels
            if (a->ref.size() > a->alt.size()) {
                type = "del";
                len = a->ref.size() - a->alt.size();
                // special case
                // a deletion implies we should be ALLELE_NULL on this haplotype
                // until the end of the deletion
                // save the range in a new map which we'll iterate over
                for (auto i : originalIndexes) {
                    // TODO check if it should be len
                    //auto d = (*deletions)[i];
                    //d.push_back(make_pair(0, 0));
                }
            } else if (a->ref.size() < a->alt.size()) {
                len = a->alt.size() - a->ref.size();
                type = "ins";
            }
        } else {
            if (a->ref.size() == a->alt.size()) {
                len = a->ref.size();
                if (a->ref.size() == 1) {
                    type = "snp";
                } else {
                    type = "mnp";
                }
            } else {
                len = abs((int) a->ref.size() - (int) a->alt.size());
                type = "complex";
            }
        }

        if (variants.find(a->position) == variants.end()) {
            Variant newvar(variantFile);
            variants[a->position] = newvar;
        }

        Variant& v = variants[a->position]; // guaranteed to exist

        if (!parseFlag.empty()) {
            v.info[parseFlag].push_back(var.sequenceName + ":" + std::to_string(var.position));
        }
        v.quality = var.quality;
        v.filter = var.filter;
        v.infoOrderedKeys = var.infoOrderedKeys;
        if (v.id.empty()) {
            v.id = var.id + "_" + std::to_string(++varidx);
        }
        //v.format = var.format;
        vector<string> gtonlyformat;
        gtonlyformat.push_back("GT");
        v.format = gtonlyformat;
        v.info["TYPE"].push_back(type);
        v.info["LEN"].push_back(convert(len));
        v.info["INV"].push_back(convert(alleleStuff[*a].in_inv));
        if (hasAf) {
            v.info["AF"].push_back(convert(alleleStuff[*a].freq));
        }
        if (hasAc) {
            v.info["AC"].push_back(convert(alleleStuff[*a].count));
        }
        if (keepInfo) {
            for (const auto&[key, _] : var.info) {
                if (key != "AF" && key != "AC" && key != "TYPE" && key != "LEN") { // don't clobber previous
                    v.info[key].push_back(alleleStuff[*a].info[key]);
                }
            }
        }

        // now, keep all the other infos if we are asked to

        v.sequenceName = var.sequenceName;
        v.position = a->position; // ... by definition, this should be == if the variant was found
        if (v.ref.size() < a->ref.size()) {
            for (auto& va : v.alt) {
                va += a->ref.substr(v.ref.size());
            }
            v.ref = a->ref;
        }
        v.alt.push_back(a->alt);

        int alleleIndex = v.alt.size();
        for (const auto& originalIndex : originalIndexes) {
            unpackedAlleleIndexes[originalIndex][v.position] = alleleIndex;
            //unpackedAlleleInversions[*i] = v.inv
        }
        // add null allele
        unpackedAlleleIndexes[ALLELE_NULL][v.position] = ALLELE_NULL;

    }

    // handle deletions. If ref length is larger than the WF matched
    // allele length make this a missing genotype for all individual
    // SNP/MNP calls that match the allele index and fall inside the
    // deletion.
    //
    // The idea is that when a deletion exists for a sample there is
    // no way a SNP/MNP gets called in that sample.
    for (auto a: alleles) {
        int len = 0;
        if (a.ref.size() && a.alt.size() && a.ref.at(0) == a.alt.at(0)
            && a.ref.size() > a.alt.size()) {
            len = a.ref.size() - a.alt.size();
        } else {
            continue;
        }
        assert(len > 0); // make sure we have a deletion
        // nullify all the variants inside of the deletion range by
        // walking all variants and checking the allele index
        // number. Note that this version relies on a sorted map of
        // variants[pos]. By default, a Map in C++ is sorted in
        // increasing order based on its key.
        vector<int>& originalIndexes = variantAlleleIndexes[a];
        auto begin = variants.upper_bound(a.position);
        auto end = variants.upper_bound(a.position + a.ref.size());
        for (auto i : originalIndexes) {
            for (auto x = begin; x != end; ++x) {
                unpackedAlleleIndexes[i][x->second.position] = ALLELE_NULL;
            }
        }
    }

    // genotypes
    for (auto& sampleName : var.sampleNames) {
        auto samplesIt = var.samples.find(sampleName);
        if (samplesIt == var.samples.end()) {
            continue;
        }
        map<string, vector<string> >& sample = samplesIt->second;
        if (sample.find("GT") == sample.end()) {
            continue;
        }
        string& genotype = sample["GT"].front();
        vector<string> genotypeStrs = split(genotype, "|/");
        vector<int> genotypeIndexes;
        for (const auto& genotypeStr : genotypeStrs) {
            int i;
            if (!convert(genotypeStr, i)) {
                genotypeIndexes.push_back(ALLELE_NULL);
            } else {
                genotypeIndexes.push_back(i);
            }
        }
        map<long unsigned int, vector<int> > positionIndexes;
        for (const auto oldIndex : genotypeIndexes) {
            for (const auto& v : variants) {
                const long unsigned int& p = v.first;
                if (oldIndex == 0) { // reference
                    positionIndexes[p].push_back(0);
                } else {
                    positionIndexes[p].push_back(unpackedAlleleIndexes[oldIndex][p]);
                }
            }
        }
        for (auto& v : variants) {
            Variant& variant = v.second;
            vector<int>& gtints = positionIndexes[v.first];
            vector<string> gtstrs;
            for (const auto i : gtints) {
                if (i != ALLELE_NULL) {
                    gtstrs.push_back(convert(i));
                } else {
                    gtstrs.push_back(".");
                }
            }
            string genotype = join(gtstrs, "|");
            // if we are keeping the geno info, pull it over here
            if (keepGeno) {
                variant.format = var.format;
                variant.samples[sampleName] = var.samples[sampleName];
            }
            // note that this will replace the old geno, but otherwise it is the same
            variant.samples[sampleName]["GT"].clear();
            variant.samples[sampleName]["GT"].push_back(genotype);
        }
    }
    for (auto v: variants) {
        cout << v.second << endl;
    }
}


} // namespace
