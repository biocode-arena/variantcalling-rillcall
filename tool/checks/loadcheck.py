#!/usr/bin/env python3
"""Validate a repeated-window timing VCF and compare each copy to the mini run."""
import argparse
import bisect
import importlib.util
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mini", type=Path)
    ap.add_argument("load_reference", type=Path)
    ap.add_argument("mini_vcf", type=Path)
    ap.add_argument("load_vcf", type=Path)
    ap.add_argument("--scorer", required=True, type=Path)
    ap.add_argument("--copies", type=int, default=12)
    args = ap.parse_args()
    spec = importlib.util.spec_from_file_location("scorer",args.scorer)
    scorer = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = scorer
    spec.loader.exec_module(scorer)
    ref = scorer.read_contig(args.load_reference,"chr20").upper()
    scorer.validate_vcf(args.load_vcf,ref)
    count, mismatches = 0, 0
    for row in scorer._read_records(args.load_vcf):
        start = row.position-1
        mismatches += ref[start:start+len(row.ref)] != row.ref.upper()
        count += 1
    bed = [int(p) for line in (args.mini/"confident.bed").read_text().splitlines() for p in line.split()[1:3]]
    lo, span = bed[0]-4096, bed[-1]-bed[0]+8192
    def entries(path, copies):
        result = [set() for _ in range(copies)]
        with path.open() as f:
            for line in f:
                if line.startswith("#"):
                    continue
                fields = line.rstrip().split("\t")
                if fields[6] not in (".","PASS"):
                    continue
                p = int(fields[1])-1
                block = (p-lo)//span
                original = p-block*span
                if 0<=block<copies and bisect.bisect_right(bed,original)%2:
                    result[block].add((original,fields[3],fields[4],fields[9].split(":")[0]))
        return result
    mini = entries(args.mini_vcf,1)[0]
    print(f"{count} records and {mismatches} REF mismatches")
    for i, copy in enumerate(entries(args.load_vcf,args.copies)):
        print(f"copy {i+1}: {len(mini-copy)} absent and {len(copy-mini)} extra relative to the mini run")


if __name__=="__main__":
    main()
