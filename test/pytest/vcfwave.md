% VCFWAVE(1) vcfwave (vcflib) | vcfwave (VCF transformation)
% Erik Garrison, Pjotr Prins and other vcflib contributors

# NAME

vcfwave - reduces complex alleles by pairwise alignment with BiWFA

# SYNOPSIS

**vcfwave**

# DESCRIPTION

**vcfwave** reduces complex alleles into simpler primitive representation using pairwise
alignment with BiWFA.

Often variant callers are not perfect. **vcfwave** with its companion tool **vcfcreatemulti** can take an existing VCF file that contains multiple complex overlapping and even nested alleles and, like Humpty Dumpty, can take them apart and put them together again in a more sane VCF output.
Thereby getting rid of false positives and often greatly simplifying the output.
We created these tools for the output from long-read pangenome genotypers - with 10K base pair realignments - and is used in the Human Pangenome Reference Consortium analyses (HPRC).

**vcfwave** realigns reference and alternate alleles with the recently introduced super fast bi-wavefront aligner (WFA).
**vcfwave** parses out the original `primitive' alleles into multiple VCF records and **vcfcreatemulti** puts them together again.
These tools can handle insertions, deletions, inversions and nested sequences.
In both tools information is tracked on original positions and genotypes are handled.
New records have IDs that reference the source record ID.
Deletion alleles will result in haploid (missing allele) genotypes overlapping the deleted region.

A typical workflow will call **vcfwave** to realign all ALT alleles against the reference and spit out simplified VCF records.
Next use a tool such as `bcftools norm -m-` to normalise the VCF records and split out multiple ALT alleles into separate VCF records.
Finally use **vcfcreatemulti** to create multi-allele VCF records again.

PERFORMANCE:

Unlike traditional aligners that run in quadratic time, the recently introduced wavefront aligner WFA runs in time O(ns+s^2), proportional to the sequence length n and the alignment score s, using O(s^2) memory (or O(s) using the ultralow/BiWFA mode). Therefore WFA does not choke on longer alignments.

Speed-wise vcfwave can still be faster. See also the [performance docs](../test/doc/performance.md) for some metrics and discussion.

READING:

See also the *humpty dumpty* companion tool [vcfcreatemulti](./vcfcreatemulti.md).

## Options

-h, --help

: shows help message and exits.

See more below.

# EXIT VALUES

**0**
: Success

**not 0**
: Failure

# EXAMPLES


<!--

    >>> from rtest import run_stdout, head, cat, sh

-->

Current command line options:

```

>>> head("vcfwave -h",69)
>
usage: vcfwave [options] [file]
>
Realign reference and alternate alleles with WFA, parsing out the
'primitive' alleles into multiple VCF records. New records have IDs that
reference the source record ID.  Genotypes/samples are handled
correctly. A SNP or MNP call is set missing (.) on a haplotype whose own
deletion from the same source record covers it. An allele produced by
several ALTs becomes one record, with AT kept only when it comes from a
single ALT. Indels are left-aligned within the source record's REF.
>
Alleles of 10 kb or more are aligned approximately by default. In a
record with such an allele and more than one ALT, an ALT can be aligned
to a similar ALT and that alignment composed with the other ALT's
alignment to REF (-C). Any alignment whose score passes the -S limit,
in practice one of long, divergent alleles, is finished piecewise. The
output is lossless, but it is not always the cheapest alignment, and it
depends on the order of the ALTs. For exact alignment use -C 0 -S 0,
which can take hours on records with many long ALTs.
>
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
>
Note the -k,--keep-info switch is no longer in use and ignored.
>
Environment:
    VCFWAVE_TIMING          If set, write one tab-separated TIMING line per alignment to
                            stderr: kind, position, target length (REF, or the ALT a hop
                            aligns to), ALT length, seconds and score (-1 if stopped).
    VCFWAVE_WINDOW_BYTES    Hold this many bytes instead of 64 MB of input read ahead and
                            output waiting to be written (see -t).
>
Type: transformation


```

vcfwave picks complex regions and simplifies nested alignments. For example:

```python

>>> sh("grep 10158243 ../samples/10158243.vcf")
grch38#chr4	10158243	>3655>3662	ACCCCCACCCCCACC	ACC,AC,ACCCCCACCCCCAC,ACCCCCACC,ACA	60	.	AC=64,3,2,3,1;AF=0.719101,0.0337079,0.0224719,0.0337079,0.011236;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3660>3662,>3655>3660>3662,>3655>3656>3657>3658>3660>3662,>3655>3656>3657>3660>3662,>3655>3656>3661>3662;NS=45;LV=0	GT	0|0	1|1	1|1	1|0	5|1	0|4	0|1	0|1	1|1	1|1	1|1	1|1	1|1	1|1	1|1	4|3	1|1	1|1	1|1	1|0	1|0	1|0	1|0	1|1	1|1	1|4	1|1	1|1	3|0	1|0	1|1	0|1	1|1	1|1	2|1	1|2	1|1	1|1	0|1	1|1	1|1	1|0	1|2	1|1	0

```

This aligns and adjusts the genotypes accordingly splitting into multiple records, one for each unique allele found in the alignments:

```python

>>> sh("vcfwave -L 1000 ../samples/10158243.vcf|grep -v ^\#")
grch38#chr4	10158243	>3655>3662_1	ACCCCCA	A	60	.	AC=3;AF=0.033708;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3657>3660>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=6;TYPE=del	GT	0|0	0|0	0|0	0|0	0|0	0|1	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	1|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|1	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0
grch38#chr4	10158243	>3655>3662_2	ACCCCCACCCCCA	A	60	.	AC=65;AF=0.730337;AN=89;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=12;TYPE=del	GT	0|0	1|1	1|1	1|0	1|1	0|0	0|1	0|1	1|1	1|1	1|1	1|1	1|1	1|1	1|1	0|0	1|1	1|1	1|1	1|0	1|0	1|0	1|0	1|1	1|1	1|0	1|1	1|1	0|0	1|0	1|1	0|1	1|1	1|1	0|1	1|0	1|1	1|1	0|1	1|1	1|1	1|0	1|0	1|1	0
grch38#chr4	10158243	>3655>3662_3	ACCCCCACCCCCAC	A	60	.	AC=3;AF=0.033708;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3660>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=13;TYPE=del	GT	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	1|0	0|1	0|0	0|0	0|0	0|0	0|0	0|0	0|1	0|0	0
grch38#chr4	10158255	>3655>3662_4	AC	A	60	.	AC=2;AF=0.022472;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3657>3658>3660>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=1;TYPE=del	GT	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|1	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	1|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0
grch38#chr4	10158257	>3655>3662_5	C	A	60	.	AC=1;AF=0.011236;AN=89;AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3661>3662;NS=45;LV=0;ORIGIN=grch38#chr4:10158243;LEN=1;TYPE=snp	GT	0|0	0|0	0|0	0|0	1|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0|0	0


```

## Source code

[vcfwave.cpp](../../src/vcfwave.cpp)

## Regression tests

The bidirectional wavefront (BiWFA) version has no problem with longer sequences (10_000bps is almost instant):

```python
# ./vcfwave -L 10000 ../samples/grch38#chr8_36353854-36453166.vcf > ../test/data/regression/vcfwave_4.vcf
>>> run_stdout("vcfwave -L 10000 ../samples/grch38#chr8_36353854-36453166.vcf", ext="vcf")
output in <a href="../data/regression/vcfwave_4.vcf">vcfwave_4.vcf</a>

# ./vcfwave -L 10000 ../samples/grch38#chr4_10083863-10181258.vcf > ../test/data/regression/vcfwave_5.vcf
>>> run_stdout("vcfwave -L 10000 ../samples/grch38#chr4_10083863-10181258.vcf", ext="vcf")
output in <a href="../data/regression/vcfwave_5.vcf">vcfwave_5.vcf</a>

# ./vcfwave -L 10000 ../samples/test_variant_drop.vcf > ../test/data/regression/vcfwave_6.vcf
>>> run_stdout("vcfwave -L 10000 ../samples/test_variant_drop.vcf", ext="vcf")
output in <a href="../data/regression/vcfwave_6.vcf">vcfwave_6.vcf</a>

```

## Multi-allelic records, deletions and genotypes

The records in vcfwave-edge-cases.vcf check that

- a primitive shared by two ALTs merges AC and the genotypes of both ALTs
- a SNP inside a deletion is missing only on the haplotype with the deletion
- a SNP on the deletion's anchor base keeps its call
- QUAL, FILTER and unphased genotypes are kept as in the input
- existing TYPE and LEN INFO fields are replaced, not repeated
- samples without GT get a missing genotype
- an ALT listed twice is one allele, with both its genotypes and AC
- a nested record listed before its parent at the same position is dropped
  like any other nested record

```python
>>> sh("vcfwave --quiet ../samples/vcfwave-edge-cases.vcf|grep -v ^\#")
chr1	100	shared_1	A	T	1234.5	q10	AC=2;AN=6;ORIGIN=chr1:100;LEN=1;TYPE=snp	GT	0|0	0|1	0|1
chr1	104	shared_2	A	T	1234.5	q10	AC=4;AN=6;ORIGIN=chr1:100;LEN=1;TYPE=snp	GT	0|1	0|1	1|1
chr1	200	inside_1	ACGTACGTAC	A	50	.	AC=1;AN=6;ORIGIN=chr1:200;LEN=9;TYPE=del	GT	1|0	0|0	0|0
chr1	204	inside_2	A	T	50	.	AC=2;AN=6;ORIGIN=chr1:200;LEN=1;TYPE=snp	GT	.|1	0|1	0|0
chr1	304	anchor_1	A	T	50	.	AC=2;AN=6;ORIGIN=chr1:300;LEN=1;TYPE=snp	GT	0|1	0|1	0|0
chr1	304	anchor_2	ACGTAC	A	50	.	AC=1;AN=6;ORIGIN=chr1:300;LEN=5;TYPE=del	GT	1|0	0|0	0|0
chr1	400	typed_1	A	T	50	.	AC=1;AN=4;TYPE=snp;LEN=1;ORIGIN=chr1:400	GT	0/1	./.	1
chr1	404	typed_2	A	T	50	.	AC=1;AN=4;TYPE=snp;LEN=1;ORIGIN=chr1:400	GT	0/1	./.	1
chr1	500	nogt_1	A	T	50	.	ORIGIN=chr1:500;LEN=1;TYPE=snp	GT	.	.	.
chr1	504	nogt_2	A	T	50	.	ORIGIN=chr1:500;LEN=1;TYPE=snp	GT	.	.	.
chr1	600	dupalt_1	AC	A	50	.	AC=3;AN=6;ORIGIN=chr1:600;LEN=1;TYPE=del	GT	1|1	1|0	0|0
chr1	700	parent_1	ACG	A	50	.	AC=1;AN=6;LV=0;ORIGIN=chr1:700;LEN=2;TYPE=del	GT	1|0	0|0	0|0
chr1	704	parent_2	A	T	50	.	AC=1;AN=6;LV=0;ORIGIN=chr1:700;LEN=1;TYPE=snp	GT	0|0	0|1	0|0

```

## Inversions

We can also handle inversions.
This test case includes one that was introduced by building a variation graph with an inversion and then decomposing it into a VCF with `vg deconstruct` and finally "popping" the inversion variant with [`vcfbub`](https://github.com/pangenome/vcfbub).

From

```
a       281     >1>9    AGCCGGGGCAGAAAGTTCTTCCTTGAATGTGGTCATCTGCATTTCAGCTCAGGAATCCTGCAAAAGACAG  CTGTCTTTTGCAGGATTCCTGTGCTGAAATGCAGATGACCGCATTCAAGGAAGAACTATCTGCCCCGGCT     60      .       AC=1;AF=1;AN=1;AT=>1>2>3>4>5>6>7>8>9,>1<8>10<6>11<4>12<2>9;NS=1;LV=0       GT      1

```

To

```python
>>> sh("vcfwave ../samples/inversion.vcf|grep INV")
##INFO=<ID=INV,Number=1,Type=String,Description="Inversion detected">
a	281	>1>9	AGCCGGGGCAGAAAGTTCTTCCTTGAATGTGGTCATCTGCATTTCAGCTCAGGAATCCTGCAAAAGACAG	CTGTCTTTTGCAGGATTCCTGTGCTGAAATGCAGATGACCGCATTCAAGGAAGAACTATCTGCCCCGGCT	60	.	AC=1;AF=1.000000;AN=1;AT=>1>2>3>4>5>6>7>8>9,>1<8>10<6>11<4>12<2>9;NS=1;LV=0;LEN=70;INV=YES;TYPE=mnp	GT	1

```

Note the `INV=YES' info.

# VALIDATING GENERATED OUTPUT

The VCF output of every regression run above is validated with
[vcfvalidate](./vcfvalidate.md):

```

>>> sh("for f in ../test/tmp/vcfwave_*.vcf; do vcfvalidate -q $f || echo FAILED $f; done; echo ALL_VALID")
ALL_VALID

```

Decomposition loses nothing: on every haplotype, the records decomposed
from an input record spell out the allele its genotype names, and records
from different input records never overlap. With `--keep-nested` the nested
records overlap their parents by design. Tiny `-C` and `-S` values, which
force chained alignment and the piecewise fallback almost everywhere, keep
every haplotype too:

```

>>> from vcfwave_roundtrip import roundtrip
>>> roundtrip("../samples/grch38#chr8_36353854-36453166.vcf")
haplotypes ok: 54468, failing: 0, overlapping across records: 0
>>> roundtrip("../samples/grch38#chr8_36353854-36453166.vcf", "--keep-nested")
haplotypes ok: 71111, failing: 0, overlapping across records: 1015
>>> roundtrip("../samples/vcfwave-edge-cases.vcf")
haplotypes ok: 38, failing: 0, overlapping across records: 0
>>> roundtrip("../samples/grch38#chr8_36353854-36453166.vcf", "-C", "100", "-S", "50")
haplotypes ok: 54468, failing: 0, overlapping across records: 0
>>> roundtrip("../samples/vcfwave-edge-cases.vcf", "-C", "100", "-S", "50")
haplotypes ok: 38, failing: 0, overlapping across records: 0

```

A record with a 12 kb REF and two ALTs, the second a few edits away from
the first, takes the default bounded path: the second ALT is aligned to
the first and that alignment is carried over to REF ("hop" below). Every
haplotype still round-trips, and here the records equal those of exact
alignment:

```

>>> from vcfwave_roundtrip import write_long_alt_vcf
>>> write_long_alt_vcf("tmp/vcfwave-long-alt.vcf")
>>> sh("VCFWAVE_TIMING=1 vcfwave --quiet tmp/vcfwave-long-alt.vcf 2>&1 >/dev/null | cut -f2 | sort | uniq -c")
      1 direct
      1 hop
>>> roundtrip("tmp/vcfwave-long-alt.vcf")
haplotypes ok: 6, failing: 0, overlapping across records: 0
>>> sh("cmp <(vcfwave --quiet tmp/vcfwave-long-alt.vcf) <(vcfwave --quiet -C 0 -S 0 tmp/vcfwave-long-alt.vcf) && echo same as exact")
same as exact

```

Short runs of edits that the chained path leaves are aligned again on
their own, so its indels come out as exact alignment writes them. On the
chr8 sample, whose 19.7 kb record takes that path, no indel shares its
first two or its last base between REF and ALT, or lacks a left anchor
base, as with `-C 0 -S 0` (multi-allelic SNP records pass through as
they are):

```

>>> sh("vcfwave --quiet ../samples/grch38#chr8_36353854-36453166.vcf | awk -F'\\t' '!/^#/ && $5 !~ /,/ && length($4) != length($5) && (substr($4,1,1) != substr($5,1,1) || (length($4) > 1 && length($5) > 1 && (substr($4,length($4)) == substr($5,length($5)) || substr($4,1,2) == substr($5,1,2))))' | wc -l")
0

```

## INFO/AT

INFO/AT holds the graph paths of REF and the source ALT. It is copied
onto the records that come from a single ALT; record `_2`, a deletion
produced by several ALTs, gets none. `--drop-at` leaves it out of every
decomposed record:

```

>>> sh("vcfwave --quiet ../samples/10158243.vcf | grep -v '^#' | cut -f3,8 | sed 's/\t.*;AT=/\tAT=/; s/;.*//'")
>3655>3662_1	AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3657>3660>3662
>3655>3662_2	AC=65
>3655>3662_3	AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3660>3662
>3655>3662_4	AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3657>3658>3660>3662
>3655>3662_5	AT=>3655>3656>3657>3658>3659>3660>3662,>3655>3656>3661>3662
>>> sh("vcfwave --quiet --drop-at ../samples/10158243.vcf | grep -v '^#' | cut -f8 | grep -c '\\(^\\|;\\)AT='")
0

```

## Threads

Records are decomposed in parallel with `-t`, and the output is the same
byte for byte as with one thread:

```

>>> sh("for f in ../samples/10158243.vcf ../samples/grch38#chr8_36353854-36453166.vcf ../samples/grch38#chr4_10083863-10181258.vcf ../samples/vcfwave-edge-cases.vcf tmp/vcfwave-long-alt.vcf; do cmp <(vcfwave --quiet -t 1 $f) <(vcfwave --quiet -t 4 $f) || echo DIFFERENT $f; done; echo checked")
checked

```

With more threads the main thread reads ahead while the oldest record is
still being decomposed. Input read ahead and output not yet written are
held to `VCFWAVE_WINDOW_BYTES` (64 MB by default); past that only the
oldest record is started, so output still moves. A window of one byte,
which allows almost no read-ahead, gives the same output on a file of
21,058 records:

```

>>> sh("f=../samples/scaffold612.vcf; vcfwave --quiet -t 1 $f > tmp/vcfwave-scaffold612-t1.vcf; grep -vc '^#' tmp/vcfwave-scaffold612-t1.vcf; for w in 1 65536 67108864; do VCFWAVE_WINDOW_BYTES=$w timeout 600 vcfwave --quiet -t 4 $f | cmp - tmp/vcfwave-scaffold612-t1.vcf || echo DIFFERENT $w; done; echo checked")
21149
checked

```

A truncated record stops vcfwave with the parser's message and a non-zero
exit status, after the records before it are written, with one thread or
several:

```

>>> sh("head -c -100 '../samples/grch38#chr4_10083863-10181258.vcf' > tmp/vcfwave-truncated.vcf; for t in 1 4; do timeout 120 vcfwave --quiet -t $t tmp/vcfwave-truncated.vcf > tmp/vcfwave-truncated.out 2> tmp/vcfwave-truncated.err; echo exit $? records $(grep -vc '^#' tmp/vcfwave-truncated.out); head -1 tmp/vcfwave-truncated.err; done")
exit 1 records 1708
error: more sample names in header than sample fields
exit 1 records 1708
error: more sample names in header than sample fields

```

# LICENSE

Copyright 2022-2025 (C) Erik Garrison, Pjotr Prins and vcflib contributors. MIT licensed.
