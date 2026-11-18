#!/usr/bin/env python3
"""Compare PASS genotypes on the supplied development slice. Local proxy only."""
import argparse
import bisect
import gzip
import importlib.util
import itertools
import re
import sys
from pathlib import Path


def normalize(pos, ref, a, b, genome):
    seqs = [ref.upper(), a.upper(), b.upper()]
    while all(seqs) and len({s[-1] for s in seqs}) == 1:
        seqs = [s[:-1] for s in seqs]
    if not all(seqs) and pos:
        while pos and (not all(seqs) or len({s[-1] for s in seqs}) == 1):
            if all(seqs):
                seqs = [s[:-1] for s in seqs]
            pos -= 1
            seqs = [genome[pos] + s for s in seqs]
    while min(map(len, seqs)) > 1 and len({s[0] for s in seqs}) == 1:
        pos += 1
        seqs = [s[1:] for s in seqs]
    return pos, seqs[0], *sorted(seqs[1:])


def variants(path, bed, genome):
    out = set()
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as handle:
        for row in handle:
            if row.startswith("#"):
                continue
            chrom, p, _, ref, alts, _, filt, _, form, sample = row.rstrip().split("\t")
            if filt not in (".", "PASS"):
                continue
            alleles = [ref, *alts.split(",")]
            gt = re.split("[/|]", sample.split(":")[0])
            if "." in gt or all(i == "0" for i in gt):
                continue
            a, b = (alleles[int(i)] for i in gt)
            rec = normalize(int(p) - 1, ref, a, b, genome)
            if bisect.bisect_right(bed, rec[0]) % 2:
                out.add(rec)
    return out


def category(rec):
    return "SNP" if all(len(s) == 1 for s in rec[1:]) else "INDEL"


def haplotypes(records, genome, l, h):
    states = {("", l, "", l)}
    for p, ref, a, b in records:
        nxt = set()
        for u, i, v, j in states:
            for x, y in {(a, b), (b, a)}:
                if (x != ref and i > p) or (y != ref and j > p):
                    continue
                s = (u + genome[i:p] + x, p + len(ref)) if x != ref else (u, i)
                t = (v + genome[j:p] + y, p + len(ref)) if y != ref else (v, j)
                nxt.add((*s, *t) if s <= t else (*t, *s))
        states = nxt
        if len(states) > 256:
            return set()
    return {tuple(sorted((u + genome[i:h], v + genome[j:h]))) for u, i, v, j in states}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("dataset", type=Path)
    ap.add_argument("vcf", type=Path)
    ap.add_argument("--scorer", type=Path, required=True)
    ap.add_argument("--errors", type=Path)
    args = ap.parse_args()
    module = importlib.util.spec_from_file_location("supplied_scorer", args.scorer)
    scorer = importlib.util.module_from_spec(module)
    sys.modules[module.name] = scorer
    module.loader.exec_module(scorer)
    genome = scorer.read_contig(args.dataset / "ref.fa", "chr20").upper()
    scorer.validate_vcf(args.vcf, genome)
    bed = []
    for row in (args.dataset / "confident.bed").read_text().splitlines():
        chrom, start, end = row.split()[:3]
        if chrom == "chr20":
            bed.extend((int(start), int(end)))
    truth = variants(args.dataset / "truth.vcf.gz", bed, genome)
    query = variants(args.vcf, bed, genome)
    exact = truth & query
    matched_t, matched_q = set(exact), set(exact)
    all_sites = sorted(truth | query)
    for _, grp in itertools.groupby(enumerate_clusters(all_sites), lambda x: x[0]):
        group = [rec for _, rec in grp]
        ts, qs = [r for r in group if r in truth], [r for r in group if r in query]
        if not ts or not qs or ts == qs:
            continue
        lo = min(r[0] for r in group)
        hi = max(r[0] + len(r[1]) for r in group)
        if haplotypes(ts, genome, lo, hi) & haplotypes(qs, genome, lo, hi):
            matched_t.update(ts)
            matched_q.update(qs)
    print("type truth called exact truth_tp query_tp fp fn precision recall f1")
    scores = []
    for kind in ("SNP", "INDEL"):
        count = lambda records: sum(category(r) == kind for r in records)
        nt, nq, nex, tt, qt = map(count, (truth, query, exact, matched_t, matched_q))
        p, r = qt / max(1, nq), tt / max(1, nt)
        f1 = 2 * p * r / max(1e-20, p + r)
        scores.append(f1)
        print(kind, nt, nq, nex, tt, qt, nq - qt, nt - tt, *(f"{x:.5f}" for x in (p, r, f1)))
    print(f"mean {sum(scores)/2:.5f}")
    if args.errors:
        with args.errors.open("w") as f:
            for tag, records in (("FN", truth - matched_t), ("FP", query - matched_q)):
                for (pos, ref, a, b) in sorted(records):
                    print(tag, category((pos, ref, a, b)), pos+1, ref, a, b, file=f, sep="\t")


def enumerate_clusters(records):
    end = -100
    number = 0
    for r in records:
        if r[0] > end + 16:
            number += 1
        end = max(end, r[0] + len(r[1]))
        yield number, r


if __name__ == "__main__":
    main()
