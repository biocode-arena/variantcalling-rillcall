#!/usr/bin/env python3
"""Make indexed, molecule-subsampled copies of the supplied development BAM."""
import argparse
import gzip
import hashlib
import heapq
import struct
import zlib
from collections import defaultdict
from pathlib import Path


class Blocks:
    def __init__(self, raw):
        self.raw = raw
        self.buf = bytearray()

    def tell(self):
        return self.raw.tell() << 16 | len(self.buf)

    def block(self):
        comp = zlib.compressobj(3, zlib.DEFLATED, -15)
        payload = comp.compress(self.buf) + comp.flush()
        size = len(payload) + 26
        self.raw.write(b"\x1f\x8b\x08\x04" + struct.pack("<IBBH", 0, 0, 255, 6))
        self.raw.write(b"BC" + struct.pack("<HH", 2, size - 1))
        self.raw.write(payload + struct.pack("<II", zlib.crc32(self.buf), len(self.buf)))
        self.buf.clear()

    def write(self, data):
        while data:
            n = min(len(data), 60000 - len(self.buf))
            self.buf.extend(data[:n])
            data = data[n:]
            if len(self.buf) == 60000:
                self.block()


def clip_gap(record, minimum):
    """Retain the longer aligned side of one gap and soft-clip the other."""
    nops = struct.unpack_from("<H", record, 12)[0]
    read_len = struct.unpack_from("<i", record, 16)[0]
    begin = 32 + record[8]
    ops = list(struct.unpack_from(f"<{nops}I", record, begin))
    gaps = [(op >> 4, j) for j, op in enumerate(ops) if op & 15 in (1, 2) and op >> 4 >= minimum]
    if not gaps:
        return record
    _, j = max(gaps)
    before, after = ops[:j], ops[j+1:]
    length = lambda path, kinds: sum(op >> 4 for op in path if op & 15 in kinds)
    lm, rm = length(before, (0, 7, 8)), length(after, (0, 7, 8))
    if max(lm, rm) < 20:
        return record
    pos = struct.unpack_from("<i", record, 4)[0]
    if lm >= rm:
        clip = read_len - length(before, (0, 1, 4, 7, 8))
        keep = before + ([(clip << 4) | 4] if clip else [])
    else:
        clip = read_len - length(after, (0, 1, 4, 7, 8))
        keep = ([(clip << 4) | 4] if clip else []) + after
        pos += length(ops[:j+1], (0, 2, 3, 7, 8))
    end = pos + length(keep, (0, 2, 3, 7, 8))
    bin_ = next((offset + (pos >> shift) for offset, shift in ((4681, 14), (585, 17), (73, 20), (9, 23), (1, 26))
                 if pos >> shift == (end-1) >> shift), 0)
    core = bytearray(record[:begin])
    struct.pack_into("<i", core, 4, pos)
    struct.pack_into("<HH", core, 10, bin_, len(keep))
    return bytes(core) + struct.pack(f"<{len(keep)}I", *keep) + record[begin+4*nops:]


def trim_read(record, keep):
    """Keep the first sequenced cycles, and project the CIGAR to that slice."""
    n = struct.unpack_from("<i", record, 16)[0]
    if n <= keep:
        return record
    flags = struct.unpack_from("<H", record, 14)[0]
    left = n - keep if flags & 16 else 0
    right = left + keep
    begin = 32 + record[8]
    nops = struct.unpack_from("<H", record, 12)[0]
    ops = struct.unpack_from(f"<{nops}I", record, begin)
    x = struct.unpack_from("<i", record, 4)[0]
    q = 0
    start, end = None, None
    path = []
    for op in ops:
        size, kind = op >> 4, op & 15
        read = kind in (0, 1, 4, 7, 8)
        ref = kind in (0, 2, 3, 7, 8)
        lo, hi = max(left, q), min(right, q+size)
        retained = max(0, hi-lo) if read else size if left < q < right and ref else 0
        if retained:
            path.append((retained << 4) | kind)
            if ref:
                pos = x+lo-q if read else x
                start = pos if start is None else start
                end = pos + retained
        q += size*read
        x += size*ref
    if start is None:
        return None
    bin_ = next((offset + (start >> shift) for offset, shift in ((4681, 14), (585, 17), (73, 20), (9, 23), (1, 26))
                 if start >> shift == (end-1) >> shift), 0)
    seq_start = begin + 4*nops
    qual_start = seq_start + (n+1)//2
    seq = record[seq_start:qual_start]
    packed = bytearray((keep+1)//2)
    for i, j in enumerate(range(left, right)):
        base = (seq[j//2] >> (0 if j%2 else 4)) & 15
        packed[i//2] |= base << (0 if i%2 else 4)
    core = bytearray(record[:begin])
    struct.pack_into("<i", core, 4, start)
    struct.pack_into("<HH", core, 10, bin_, len(path))
    struct.pack_into("<i", core, 16, keep)
    return bytes(core) + struct.pack(f"<{len(path)}I", *path) + packed + record[qual_start+left:qual_start+right]


def records(handle, minimum, trim):
    pending = []
    order = 0
    while size := handle.read(4):
        record = handle.read(struct.unpack("<i", size)[0])
        if not minimum and not trim:
            yield record
            continue
        rid, pos = struct.unpack_from("<ii", record)
        while pending and pending[0][:2] < (rid, pos):
            yield heapq.heappop(pending)[3]
        if minimum:
            record = clip_gap(record, minimum)
        if trim:
            record = trim_read(record, trim)
            if record is None:
                continue
        heapq.heappush(pending, (rid, struct.unpack_from("<i", record, 4)[0], order, record))
        order += 1
    while pending:
        yield heapq.heappop(pending)[3]


def read_header(handle):
    if handle.read(4) != b"BAM\1":
        raise ValueError("BAM header expected")
    integer = lambda: struct.unpack("<i", handle.read(4))[0]
    header = handle.read(integer())
    references = []
    for _ in range(integer()):
        n = integer()
        references.append(struct.pack("<i", n) + handle.read(n+4))
    return header, references


def indexed_bam(dest, header, references, alignments):
    nref = len(references)
    with dest.open("wb") as raw:
        blocks = Blocks(raw)
        blocks.write(b"BAM\1" + struct.pack("<i", len(header)) + header + struct.pack("<i", nref))
        for reference in references:
            blocks.write(reference)
        bins = [defaultdict(list) for _ in range(nref)]
        linear = [dict() for _ in range(nref)]
        for rec in alignments:
            size = struct.pack("<i", len(rec))
            rid, pos = struct.unpack_from("<ii", rec)
            bin_, nops = struct.unpack_from("<HH", rec, 10)
            beg = blocks.tell()
            blocks.write(size + rec)
            end = blocks.tell()
            if rid < 0:
                continue
            chunks = bins[rid][bin_]
            if chunks and chunks[-1][1] == beg:
                chunks[-1][1] = end
            else:
                chunks.append([beg, end])
            ops = struct.unpack_from(f"<{nops}I", rec, 32+rec[8])
            length = sum(op >> 4 for op in ops if op & 15 in (0, 2, 3, 7, 8))
            for win in range(pos >> 14, ((pos+max(1, length)-1) >> 14)+1):
                linear[rid].setdefault(win, beg)
        if blocks.buf:
            blocks.block()
        blocks.block()
    with Path(str(dest)+".bai").open("wb") as index:
        index.write(b"BAI\1" + struct.pack("<i", nref))
        for contig, intervals in zip(bins, linear):
            index.write(struct.pack("<i", len(contig)))
            for bin_, chunks in contig.items():
                index.write(struct.pack("<Ii", bin_, len(chunks)))
                for beg, end in chunks:
                    index.write(struct.pack("<QQ", beg, end))
            n = max(intervals, default=-1) + 1
            index.write(struct.pack("<i", n))
            for i in range(n):
                index.write(struct.pack("<Q", intervals.get(i, 0)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--fraction", type=float, default=1.0)
    ap.add_argument("--clip-gap", type=int, default=0, help="soft-clip one side of a CIGAR gap of at least this length")
    ap.add_argument("--trim", type=int, default=0, help="retain this many sequenced cycles per read")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--platform", choices=("ILLUMINA", "PACBIO", "ONT", "absent"))
    args = ap.parse_args()
    key = struct.pack("<Q", args.seed)
    threshold = args.fraction * 2**64
    with gzip.open(args.source, "rb") as f:
        header, references = read_header(f)
        if args.platform:
            header = header.replace(b"\tPL:ILLUMINA", b"" if args.platform == "absent" else b"\tPL:" + args.platform.encode())
        def select():
            for rec in records(f, args.clip_gap, args.trim):
                if args.fraction < 1:
                    name = rec[32:31+rec[8]]
                    digest = hashlib.blake2b(name, key=key, digest_size=8).digest()
                    if int.from_bytes(digest, "little") >= threshold:
                        continue
                yield rec
        indexed_bam(args.dest, header, references, select())


if __name__ == "__main__":
    main()
