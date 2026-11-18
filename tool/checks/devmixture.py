#!/usr/bin/env python3
"""Exercise mapping uncertainty by adding reads from a scripted second copy.

The copy is made from the development reference and random edits. This
controlled mixture measures sensitivity to these particular assumptions.
"""
import argparse
import bisect
import gzip
import hashlib
import random
import struct
from pathlib import Path

from devsubset import indexed_bam, read_header, records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--seed", type=int, default=43)
    parser.add_argument("--foreign", type=float, default=136/256)
    parser.add_argument("--divergence", type=float, default=0.014)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    ref = b"".join(x.strip() for x in (args.data / "ref.fa").read_bytes().splitlines() if not x.startswith(b">")).upper()
    with (args.data / "confident.bed").open() as f:
        limits = [tuple(map(int, x.split()[1:3])) for x in f]
    lo, hi = limits[0][0]-300, limits[-1][1]+300
    bases = b"ACGT"
    positions, variants = [], []
    i = lo
    while i < hi:
        i += 1 + int(rng.expovariate(args.divergence))
        if i >= hi:
            break
        if rng.random() < 0.84:
            new = bytes([rng.choice([c for c in bases if c != ref[i]])])
            deleted = 1
        else:
            size = 1 + int(rng.expovariate(0.66))
            add = rng.random() < 0.5
            deleted = 0 if add else size
            new = bytes(rng.choice(bases) for _ in range(size)) if add else b""
        positions.append(i)
        variants.append((deleted, new))
        i += deleted
    table = bytes([bases.index(i) if i in bases else 4 for i in range(256)])
    packed_pair = [1, 2, 4, 8, 15]
    def homolog(pos, n):
        cur, left, chunks, ops = pos, n, [], []
        def append(op, length):
            if length:
                if ops and ops[-1]&15 == op:
                    ops[-1] += length << 4
                else:
                    ops.append((length << 4) | op)
        j = bisect.bisect_left(positions, pos)
        while left and j < len(positions) and positions[j] < cur+left:
            p = positions[j]
            old, new = variants[j]
            j += 1
            count = p-cur
            chunks.append(ref[cur:p])
            append(0, count)
            left -= count
            if len(new) == old:
                chunks.append(new)
                append(0, old)
                left -= old
            elif new:
                take = min(len(new), left)
                chunks.append(new[:take])
                append(1, take)
                left -= take
            else:
                append(2, old)
            cur = p+old
        chunks.append(ref[cur:cur+left])
        append(0, left)
        coded = b"".join(chunks).translate(table)
        if len(coded)%2:
            coded += bytes([4])
        return bytes((packed_pair[a]<<4)|packed_pair[b] for a,b in zip(coded[::2], coded[1::2])), ops, cur+left

    counts = [0]*3
    key = struct.pack("<Q", args.seed)
    def mixture(source):
        for rec in records(source, 0, 0):
            rid, pos = struct.unpack_from("<ii", rec)
            flags = struct.unpack_from("<H", rec, 14)[0]
            if (pos//8192)%3 == 1 or flags & 0xf04 or pos < lo or pos+160 > hi:
                yield rec
                continue
            name = rec[32:31+rec[8]]
            draws = hashlib.blake2b(name, key=key, digest_size=16).digest()
            if draws[0] < 204:
                local = bytearray(rec)
                overlaps = bisect.bisect_left(positions, pos+125)-bisect.bisect_left(positions, pos+20)
                high = 73 if overlaps and draws[4]<150 else 27
                q = [0, 0, 2, 7, 14, 21][draws[2]%6] if draws[1]>=high else 58
                local[9] = min(q, local[9])
                counts[0] += 1
                yield local
            if draws[5] >= 256*args.foreign:
                continue
            n = struct.unpack_from("<i", rec, 16)[0]
            code, path, end = homolog(pos, n)
            beg = 32+rec[8]
            old_ops = struct.unpack_from("<H", rec, 12)[0]
            qstart = beg + 4*old_ops + (n+1)//2
            clone = bytearray(rec[:beg])
            clone[32:beg-1] = (int(name,16)^0x5b36fcad030ae164).to_bytes(8,"big").hex().encode()
            clone[9] = [0, 0, 0, 3, 7, 11, 16, 24, 34][draws[6]%9]
            bin_ = next((off+(pos>>s) for off,s in ((4681,14),(585,17),(73,20),(9,23),(1,26))
                         if pos>>s == (end-1)>>s), 0)
            struct.pack_into("<HH", clone, 10, bin_, len(path))
            counts[1] += 1
            yield bytes(clone)+struct.pack(f"<{len(path)}I", *path)+code+rec[qstart:qstart+n]
    with gzip.open(args.data / "reads.bam","rb") as source:
        header, references = read_header(source)
        indexed_bam(args.dest, header, references, mixture(source))
    print(f"{counts[0]} retained alignments with altered MAPQ and {counts[1]} second-copy alignments")


if __name__ == "__main__":
    main()
