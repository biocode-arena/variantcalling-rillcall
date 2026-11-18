#!/usr/bin/env python3
"""Repeat the supplied alignment window at shifted coordinates for timing."""
import argparse
import gzip
import struct
from pathlib import Path

from devsubset import indexed_bam, read_header, records


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--copies", type=int, default=12)
    args = ap.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    bed = [tuple(map(int, s.split()[1:3])) for s in (args.data / "confident.bed").read_text().splitlines()]
    lo, hi = bed[0][0]-4096, bed[-1][1]+4096
    span = hi - lo
    fa = bytearray(b"".join(line.rstrip() for line in (args.data/"ref.fa").read_bytes().splitlines() if not line.startswith(b">")))
    if lo < 0 or lo + args.copies*span > len(fa):
        raise ValueError("copies extend beyond contig")
    block = fa[lo:hi]
    for k in range(1, args.copies):
        fa[lo+k*span:hi+k*span] = block
    with (args.dest/"ref.fa").open("wb") as ref:
        ref.write(b">chr20\n")
        for i in range(0,len(fa),70):
            ref.write(fa[i:i+70]+b"\n")
    (args.dest/"ref.fa.fai").write_text(f"chr20\t{len(fa)}\t7\t70\t71\n")
    with gzip.open(args.data/"reads.bam","rb") as source:
        header, refs = read_header(source)
    target = next(i for i,r in enumerate(refs) if r[4:-4]==b"chr20\0")
    def shifted():
        for k in range(args.copies):
            with gzip.open(args.data/"reads.bam","rb") as source:
                read_header(source)
                for record in records(source,0,0):
                    rid, pos = struct.unpack_from("<ii", record)
                    if rid!=target or not lo<=pos<hi:
                        continue
                    r = bytearray(record)
                    shift = k*span
                    struct.pack_into("<i",r,4,pos+shift)
                    mr,mp = struct.unpack_from("<ii",r,20)
                    if mr==rid and lo<=mp<hi:
                        struct.pack_into("<i",r,24,mp+shift)
                    if k:
                        name = int(r[32:31+r[8]],16)^(k*0x9e3779b97f4a7c15 & ((1<<64)-1))
                        r[32:31+r[8]] = f"{name:016x}".encode()
                    n = struct.unpack_from("<H",r,12)[0]
                    ops = struct.unpack_from(f"<{n}I",r,32+r[8])
                    end = pos+shift+max(1,sum(op>>4 for op in ops if op&15 in (0,2,3,7,8)))
                    bin_ = next((off+((pos+shift)>>s) for off,s in ((4681,14),(585,17),(73,20),(9,23),(1,26))
                                 if (pos+shift)>>s == (end-1)>>s),0)
                    struct.pack_into("<H",r,10,bin_)
                    yield r
    indexed_bam(args.dest/"reads.bam",header,refs,shifted())
    print(f"{args.copies} copies, {span} reference bases per block")


if __name__=="__main__":
    main()
