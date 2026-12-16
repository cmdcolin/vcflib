% -*- coding: utf-8 -*-

# Variant parser and writer

Every vcflib tool reads records with `VariantCallFile::getNextVariant`,
which parses each line with `Variant::parse`, and most write them back with
`operator<<`. `vcfcat` does only that, so its output shows what the parser
keeps of a record. vcfcat exits with status 1 when it is given one file, so
each call below adds a header-only file, `tmp/none.vcf`, which adds no
records. The FFI tests for `getNextLine` and tabix regions are in
[pyvcflib.md](./pyvcflib.md).

<!--

    >>> from rtest import run_stdout, head, cat, sh
    >>> import os
    >>> os.makedirs("tmp", exist_ok=True)
    >>> def write(name, text):
    ...     with open(name, "w") as f:
    ...         _ = f.write(text)
    >>> HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"
    >>> write("tmp/none.vcf", HEADER)

-->

## Records with unusual INFO, QUAL and sample fields

The records in [variant-parser.vcf](../data/inputs/variant-parser.vcf)
check that

- an INFO value containing '=' (`X=p.=`, HGVS for a synonymous change, or
  base64 padding) is kept whole
- a key with an empty value (`E=`) is written back as `E=`
- flags keep their place among the other keys
- a repeated key collects the values of every occurrence, and is written
  with all of them at each occurrence, as before
- an empty QUAL is written as 0, as '.' is, not as the QUAL of the record
  before it
- '.' INFO and FILTER are kept, and a sample with fewer fields than FORMAT
  is padded with '.'
- an empty INFO entry (`;;`) and an empty sample field are kept as they are
- a record with a different FORMAT gets its own sample values

```python
>>> sh("vcfcat data/inputs/variant-parser.vcf tmp/none.vcf | grep -v '^##'")
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  s1      s2
chr1    100     equals  A       T       50      PASS    AC=1;X=p.=;F;B64=YWJj=  GT:DP   0|1:5   1|1:7
chr1    200     emptyvalue      A       T       50      PASS    AC=1;E=;F       GT:DP   0|1:5   1|1:7
chr1    300     flags   A       T,G     50      PASS    F;G;AC=1,1      GT:DP   0|1:5   1|2:7
chr1    400     duplicate       A       T       50      PASS    AC=1,2;DP=3;AC=1,2;F;F  GT:DP   0|1:5   1|1:7
chr1    500     emptyqual       A       T       0       PASS    AC=1    GT:DP   0|1:5   1|1:7
chr1    600     .       A       T       0       .       .       GT:DP   0|1:.   .:.
chr1    700     emptyentry      A       T       50      PASS    AC=1;;F GT:DP   0|1:    1|1:7
chr1    800     newformat       A       T       50      PASS    AC=1    DP:GT   5:0|1   7:1|1

```

## Trailing tab

A tab after the last column is an empty extra column. After INFO it is an
empty FORMAT, which is written back; after the last sample it is a sample
field without a sample name, which is an error:

```python
>>> write("tmp/variant-parser-tab-info.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tT\t50\tPASS\tAC=1\t\n")
>>> sh("vcfcat tmp/variant-parser-tab-info.vcf tmp/none.vcf | tail -1 | cat -A")
chr1^I100^I.^IA^IT^I50^IPASS^IAC=1^I$
>>> write("tmp/variant-parser-tab-sample.vcf", HEADER + "chr1\t100\t.\tA\tT\t50\tPASS\tAC=1\tGT\t0|1\t\n")
>>> sh("vcfcat tmp/variant-parser-tab-sample.vcf tmp/none.vcf 2>&1 >/dev/null | sed -n 1p; echo exit ${PIPESTATUS[0]}")
error: more sample fields than samples listed in header
exit 1

```

## Blank lines

A blank line is not a record. Straight after the header it used to end the
file without an error, so records after it were lost and a header-only
file ending in a blank line was accepted. Now it fails like a blank line
anywhere else, with the parser's message and exit status 1, after the
header is written:

```python
>>> write("tmp/variant-parser-blank-first.vcf", HEADER + "\nchr1\t100\t.\tA\tT\t50\tPASS\tAC=1\tGT\t0|1\n")
>>> sh("vcfcat tmp/variant-parser-blank-first.vcf tmp/none.vcf 2>&1 | grep -v '^##'; echo exit ${PIPESTATUS[0]}")
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  s1
broken VCF record (less than 7 fields)
Input line:
exit 1
>>> write("tmp/variant-parser-header-blank.vcf", HEADER + "\n")
>>> sh("vcfcat tmp/variant-parser-header-blank.vcf tmp/none.vcf 2>&1 | grep -v '^##'; echo exit ${PIPESTATUS[0]}")
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  s1
broken VCF record (less than 7 fields)
Input line:
exit 1
>>> write("tmp/variant-parser-blank-last.vcf", HEADER + "chr1\t100\t.\tA\tT\t50\tPASS\tAC=1\tGT\t0|1\n\n")
>>> sh("vcfcat tmp/variant-parser-blank-last.vcf tmp/none.vcf 2>&1 | grep -v '^##'; echo exit ${PIPESTATUS[0]}")
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  s1
chr1    100     .       A       T       50      PASS    AC=1    GT      0|1
broken VCF record (less than 7 fields)
Input line:
exit 1

```

A header-only file without a blank line has no records and exit status 0:

```python
>>> write("tmp/variant-parser-header-only.vcf", HEADER)
>>> sh("vcfcat tmp/variant-parser-header-only.vcf tmp/none.vcf 2>&1 | grep -v '^##'; echo exit ${PIPESTATUS[0]}")
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  s1
exit 0

```

A bgzipped, indexed file with no records is done after the first read, so
a tool that loops on `done()`, as vcfaddinfo does, stops instead of
waiting for a record that never comes:

```python
>>> sh("timeout 20 vcfaddinfo data/inputs/variant-parser.vcf data/inputs/header-only.vcf.gz | grep -vc '^#'; echo exit ${PIPESTATUS[0]}")
8
exit 0

```

## Source code

[Variant.cpp](../../src/Variant.cpp)
