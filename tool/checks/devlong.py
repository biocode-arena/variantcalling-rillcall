#!/usr/bin/env python3
"""Construct a noisy, long-CIGAR development fixture from the supplied slice.

This checks technical behavior under controlled read errors. The resulting
reads have scripted alignment coordinates and are not empirical platform data.
"""
import argparse
import gzip
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

from devsubset import Blocks


def reference_haplotypes(data, rng):
    bed = [tuple(map(int, x.split()[1:3])) for x in (data / "confident.bed").read_text().splitlines()]
    lo, hi = bed[0][0], bed[-1][1]
    ref = b"".join(x.strip() for x in (data / "ref.fa").read_bytes().splitlines() if not x.startswith(b">")).upper()
    edits = [[], []]
    with gzip.open(data / "truth.vcf.gz", "rt") as truth:
        for row in truth:
            if row.startswith("#"):
                continue
            _, p, _, old, alts, _, _, _, _, gt = row.rstrip().split("\t")
            pos = int(p) - 1
            if pos < lo or pos + len(old) > hi:
                continue
            alleles = [old, *alts.split(",")]
            indexes = list(map(int, gt.split(":")[0].replace("|", "/").split("/")))
            if rng.integers(2):
                indexes.reverse()
            for h, index in enumerate(indexes):
                if index and (not edits[h] or pos >= edits[h][-1][0] + len(edits[h][-1][1])):
                    edits[h].append((pos, old.encode(), alleles[index].encode()))
    out = []
    for changes in edits:
        bases, coords = [], []
        cursor = lo
        for pos, old, new in changes:
            bases.extend((ref[cursor:pos], new))
            coords.append(np.arange(cursor, pos, dtype=np.int32))
            coords.append(pos + np.minimum(np.arange(len(new), dtype=np.int32), len(old)-1))
            cursor = pos + len(old)
        bases.append(ref[cursor:hi])
        coords.append(np.arange(cursor, hi, dtype=np.int32))
        seq = np.frombuffer(b"".join(bases), dtype=np.uint8)
        breaks = np.r_[0, np.where(seq[1:] != seq[:-1])[0]+1, len(seq)]
        run = np.repeat(np.diff(breaks), np.diff(breaks))
        out.append((seq, np.concatenate(coords), run))
    return ref, lo, hi, out


def bin_number(lo, hi):
    for offset, shift in ((4681, 14), (585, 17), (73, 20), (9, 23), (1, 26)):
        if lo >> shift == (hi-1) >> shift:
            return offset + (lo >> shift)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--platform", choices=("PACBIO", "ONT"), required=True)
    ap.add_argument("--seed", type=int, default=19)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    ref, lo, hi, haps = reference_haplotypes(args.data, rng)
    ont = args.platform == "ONT"
    starts = [(lo, min(hi, lo + 450000), 0, True)]
    span = 23000 if ont else 14000
    for _ in range(int(35*(hi-lo)/span)):
        length = int(rng.uniform(0.60, 1.40)*span)
        start = int(rng.integers(lo-length+1, hi))
        if min(hi, start+length)-max(lo, start) > 250:
            starts.append((max(lo, start), min(hi, start+length), int(rng.integers(2)), False))
    starts.sort()
    bins = defaultdict(list)
    linear = {}
    table = np.full(256, 15, dtype=np.uint8)
    for c, v in zip(b"ACGT", [1, 2, 4, 8]):
        table[c] = v
    dna = np.frombuffer(b"ACGT", dtype=np.uint8)
    ext_count = 0
    with args.dest.open("wb") as raw:
        blocks = Blocks(raw)
        header = (f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20\tLN:{len(ref)}\n"
                  f"@RG\tID:fixture\tPL:{args.platform}\tSM:fixture\n").encode()
        blocks.write(b"BAM\1" + struct.pack("<i", len(header)) + header + struct.pack("<ii", 1, 6) + b"chr20\0" + struct.pack("<i", len(ref)))
        for i, (start, end, h, long_cigar) in enumerate(starts):
            seq, positions, runs = haps[h]
            a, b = np.searchsorted(positions, [start, end])
            src = seq[a:b]
            hp = np.maximum(runs[a:b] - 3, 0)
            n = len(src)
            reverse = int(rng.integers(2))
            biased = np.where(src == b"AT"[reverse], 1.30, 0.87)
            remove = rng.random(n) < biased * np.minimum(0.18, (0.0018+0.013*hp) if ont else (0.00013+0.0020*hp))
            remove[[0, -1]] = False
            insert = (rng.random(n) < np.minimum(0.09, (0.0012 + 0.003*hp) if ont else (0.0001 + 0.0008*hp))) & ~remove
            times = (~remove).astype(np.int32) + insert
            bases = np.repeat(src, times)
            coord = np.repeat(positions[a:b], times)
            called_hp = np.repeat(hp, times)
            sub = rng.random(len(bases)) < (0.008 if ont else 0.0007)
            bases[sub] = rng.choice(dna, int(np.sum(sub)))
            quality = np.clip((27 if ont else 36) - 1.1*called_hp + rng.normal(0, 4, len(bases)) - 10*sub, 4, 45).astype(np.uint8)
            delta = np.diff(coord, prepend=coord[0]-1)
            ops = np.where(delta == 0, 1, 0).astype(np.uint32)
            gaps = np.where(delta > 1)[0]
            cuts = np.unique(np.r_[0, len(ops), np.where(ops[1:] != ops[:-1])[0]+1, gaps])
            words = []
            for left, right in zip(cuts[:-1], cuts[1:]):
                if delta[left] > 1:
                    words.append(((int(delta[left])-1) << 4) | 2)
                if long_cigar:
                    words.extend([16 | int(ops[left])] * int(right-left))
                else:
                    words.append((int(right-left) << 4) | int(ops[left]))
            soft = 35000 if long_cigar else int(rng.integers(0, 45))
            if soft:
                words = [(soft << 4) | 4] + words
                bases = np.r_[rng.choice(dna, soft), bases]
                quality = np.r_[np.full(soft, 9, dtype=np.uint8), quality]
            if not long_cigar and i % 9 == 0:
                words += [(30 << 4) | 5]
            pos = int(coord[0])
            aln_end = int(coord[-1])+1
            # The fixtures all have a unique sorted start apart from ties
            # within a homopolymer at the slice's left boundary.
            nseq = len(bases)
            extra = b""
            if len(words) > 65535:
                ext_count += 1
                extra = b"CGBI" + struct.pack("<I", len(words)) + np.array(words, dtype="<u4").tobytes()
                words = [(nseq << 4) | 4, ((aln_end-pos) << 4) | 3]
            packed = table[bases]
            if nseq % 2:
                packed = np.r_[packed, np.uint8(0)]
            packed = (packed[::2] << 4 | packed[1::2]).tobytes()
            name = f"{i:016x}\0".encode()
            bin_ = bin_number(pos, aln_end)
            for supplementary in ([0, 2048] if i % 89 == 0 else [0]):
                core = struct.pack("<iiBBHHHiiii", 0, pos, len(name), 60, bin_, len(words), (16*reverse) | supplementary, nseq, -1, -1, 0)
                rec = core + name + np.array(words, dtype="<u4").tobytes() + packed + quality.tobytes() + b"RGZfixture\0" + extra
                beg = blocks.tell()
                blocks.write(struct.pack("<i", len(rec)) + rec)
                finish = blocks.tell()
                chunks = bins[bin_]
                if chunks and chunks[-1][1] == beg:
                    chunks[-1][1] = finish
                else:
                    chunks.append([beg, finish])
                for win in range(pos >> 14, ((aln_end-1) >> 14)+1):
                    linear.setdefault(win, beg)
        if blocks.buf:
            blocks.block()
        blocks.block()
    with Path(str(args.dest)+".bai").open("wb") as idx:
        idx.write(b"BAI\1" + struct.pack("<ii", 1, len(bins)))
        for bin_, chunks in bins.items():
            idx.write(struct.pack("<Ii", bin_, len(chunks)))
            for chunk in chunks:
                idx.write(struct.pack("<QQ", *chunk))
        n = max(linear) + 1
        idx.write(struct.pack("<i", n))
        for i in range(n):
            idx.write(struct.pack("<Q", linear.get(i, 0)))
    print(f"{len(starts)} source alignments and {ext_count} extended CIGAR source alignment(s)")


if __name__ == "__main__":
    main()
