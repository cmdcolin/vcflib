"""Haplotype round trip for vcfwave.

For every input record and haplotype, the allele named by the input GT must
equal the sequence rebuilt from the output records decomposed from that input
record (tied by ID and INFO/ORIGIN) that carry a non-reference allele on the
same haplotype. Output records of different input records must not overlap
on any haplotype.
"""
import os
import random
import re
from collections import Counter, defaultdict
from subprocess import PIPE, run


def parse(lines):
    samples, records = [], []
    for line in lines:
        if line.startswith("##") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            samples = f[9:]
            continue
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        fmt = f[8].split(":") if len(f) > 8 else []
        gt = fmt.index("GT") if "GT" in fmt else None
        haps = [re.split(r"[|/]", s.split(":")[gt]) if gt is not None else ["."] for s in f[9:]]
        records.append(dict(pos=int(f[1]), id=f[2], ref=f[3], alts=f[4].split(","), info=info, haps=haps))
    return samples, records


def trimmed(pos, ref, alt):
    n = 0
    while n < min(len(ref), len(alt)) and ref[n] == alt[n]:
        n += 1
    return pos + n, ref[n:], alt[n:]


def rebuild(rec, primitives):
    seq, cursor, start = [], rec["pos"], rec["pos"]
    for pos, ref, alt in sorted((trimmed(*p) for p in primitives), key=lambda p: (p[0], len(p[1]) > 0)):
        inside = pos >= cursor and pos + len(ref) <= start + len(rec["ref"])
        if not inside or rec["ref"][pos - start:pos - start + len(ref)] != ref:
            return None
        seq += [rec["ref"][cursor - start:pos - start], alt]
        cursor = pos + len(ref)
    return "".join(seq + [rec["ref"][cursor - start:]])


def check(inputs, outputs, keep_nested):
    by_source = defaultdict(list)
    for o in outputs:
        origin = int(o["info"]["ORIGIN"].rsplit(":", 1)[1]) if "ORIGIN" in o["info"] else o["pos"]
        source = (re.sub(r"_\d+$", "", o["id"]) if "ORIGIN" in o["info"] else o["id"], origin)
        o["source"] = source
        by_source[source].append(o)
    results = Counter()
    for rec in inputs:
        if not keep_nested and rec["info"].get("LV", "0") != "0":
            continue
        outs = by_source[(rec["id"], rec["pos"])]
        for s, haplotypes in enumerate(rec["haps"]):
            for k, allele in enumerate(haplotypes):
                calls = [o["haps"][s][k] for o in outs]
                if allele == ".":
                    ok = all(c == "." for c in calls)
                else:
                    called = [(o["pos"], o["ref"], o["alts"][int(c) - 1]) for o, c in zip(outs, calls) if c not in (".", "0")]
                    expected = rec["ref"] if allele == "0" else rec["alts"][int(allele) - 1]
                    ok = bool(outs) and rebuild(rec, called) == expected
                results["ok" if ok else "failing"] += 1
    for s in range(len(inputs[0]["haps"]) if inputs else 0):
        for k in range(max(len(r["haps"][s]) for r in inputs)):
            spans = sorted(
                (p, p + len(r), o["source"])
                for o in outputs
                if k < len(o["haps"][s]) and o["haps"][s][k] not in (".", "0")
                for p, r, _ in [trimmed(o["pos"], o["ref"], o["alts"][int(o["haps"][s][k]) - 1])]
            )
            results["overlapping"] += sum(
                1 for a, b in zip(spans, spans[1:]) if b[0] < a[1] and a[2] != b[2]
            )
    return results


def roundtrip(path, *options):
    out = run(["vcfwave", "--quiet", *options, path], stdout=PIPE, stderr=PIPE, text=True, check=True).stdout
    samples, inputs = parse(open(path))
    out_samples, outputs = parse(out.splitlines())
    assert samples == out_samples, "sample columns differ"
    r = check(inputs, outputs, "--keep-nested" in options)
    print(f"haplotypes ok: {r['ok']}, failing: {r['failing']}, overlapping across records: {r['overlapping']}")


def write_long_alt_vcf(path, length=12000, seed=7):
    """Write one record with a REF of `length` random bases and two ALTs.
    ALT 1 differs from REF by a few small edits and ALT 2 by two more on top
    of ALT 1. ALT 1 is closer to REF in length, so with the default -C it is
    aligned to REF first, and ALT 2 is aligned to ALT 1."""
    rng = random.Random(seed)
    ref = "".join(rng.choice("ACGT") for _ in range(length))

    def edited(seq, edits):
        for pos, deleted, inserted in sorted(edits, reverse=True):
            seq = seq[:pos] + inserted + seq[pos + deleted:]
        return seq

    def other(base):
        return "C" if base == "A" else "A"

    alt1 = edited(ref, [(1000, 1, other(ref[1000])), (4000, 5, ""), (8000, 0, "GATTACA")])
    alt2 = edited(alt1, [(2000, 1, other(alt1[2000])), (10000, 0, "TT")])
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##contig=<ID=chr1,length=100000>\n")
        f.write('##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n')
        f.write('##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles">\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n")
        f.write(f"chr1\t1001\tlong\t{ref}\t{alt1},{alt2}\t60\t.\tAC=3,2;AN=6\tGT\t0|1\t1|2\t2|1\n")
