"""Make optional stress inputs from the supplied mini data. Run from work/."""

import argparse
import csv
import gzip
from pathlib import Path
import struct

import numpy as np


def read_fasta(path):
    records = {}
    with path.open() as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            else:
                records[name].append(line.strip())
    return {name: "".join(lines) for name, lines in records.items()}


def i32(stream):
    return struct.unpack("<i", stream.read(4))[0]


def depth_for_fragments(path, chunks, depths):
    # This development surrogate uses read length for reference span and drops
    # secondary and supplementary alignments. The runtime BAM reader is separate.
    with gzip.open(path, "rb") as bam:
        if bam.read(4) != b"BAM\1":
            raise ValueError(f"Invalid BAM header in {path}")
        bam.read(i32(bam))
        refs, coverage = [], []
        for _ in range(i32(bam)):
            refs.append(bam.read(i32(bam))[:-1].decode())
            coverage.append(np.zeros(i32(bam) + 1, dtype=np.int32))
        while raw := bam.read(4):
            record = bam.read(struct.unpack("<i", raw)[0])
            rid, pos, _, flags, length, _, _, _ = struct.unpack_from("<iiIIiiii", record)
            if rid < 0 or (flags >> 16) & (4 + 256 + 2048):
                continue
            counts = coverage[rid]
            counts[pos] += 1
            counts[min(pos + length, len(counts) - 1)] -= 1
        for name, deltas in zip(refs, coverage):
            counts = deltas.cumsum()
            for begin, end, idx in chunks[name]:
                interior = counts[begin + 60:end - 60]
                depths[idx].extend((interior.mean(), interior.var()))


def fragment(args):
    src, dst = args.source, args.output
    dst.mkdir(exist_ok=True)
    sequences = read_fasta(src / "contigs.fna")
    with (src / "truth.tsv").open() as f:
        truth = {r["contig"]: r for r in csv.DictReader(f, delimiter="\t")}
    rng = np.random.default_rng(159107)
    ranges = {}
    lengths = []
    with (dst / "contigs.fna").open("w") as fa, (dst / "truth.tsv").open("w") as gold:
        print("contig", "genome", "length", "purity", "n_reads", "ambiguous", sep="\t", file=gold)
        for name, seq in sequences.items():
            begin = 0
            ranges[name] = []
            while begin < len(seq):
                end = min(len(seq), begin + int(rng.integers(*args.lengths)))
                if len(seq) - end < min(1200, args.lengths[0]):
                    end = len(seq)
                idx = len(lengths)
                ranges[name].append((begin, end, idx))
                lengths.append(end - begin)
                print(f">f{idx}", seq[begin:end], sep="\n", file=fa)
                row = truth[name]
                print(f"f{idx}", row["genome"], end - begin, row["purity"], 0,
                      row["ambiguous"], sep="\t", file=gold)
                begin = end
    depth = [[] for _ in lengths]
    for bam in (src / "bams").read_text().splitlines():
        depth_for_fragments(src / bam, ranges, depth)
    with (src / "depth.tsv").open() as template, (dst / "depth.tsv").open("w") as out:
        out.write(template.readline())
        for i, (length, row) in enumerate(zip(lengths, depth)):
            print(f"f{i}", length, sum(row[::2]), *row, sep="\t", file=out)
    (dst / "bams").write_text("-\n")
    print(len(lengths), "fragments", sum(lengths), "bp")


def copies(args):
    src, dst = args.source, args.output
    dst.mkdir(exist_ok=True)
    fasta = (src / "contigs.fna").read_bytes().splitlines()
    depth = (src / "depth.tsv").read_text().splitlines()
    ids = [s.split("\t")[:2] for s in depth[1:]]
    coverage = np.array([s.split("\t")[3:] for s in depth[1:]], dtype=float)
    rng = np.random.default_rng(args.seed)
    with (dst / "contigs.fna").open("wb", buffering=4 * 1024**2) as fa, (dst / "depth.tsv").open("w") as out:
        print(depth[0], file=out)
        for j in range(args.count):
            tag = f"r{j}_"
            prefix = tag.encode()
            for k in range(0, len(fasta), 2):
                fa.write(b">" + prefix + fasta[k][1:] + b"\n" + fasta[k + 1] + b"\n")
            scale = np.exp(rng.uniform(-args.spread, args.spread, coverage.shape[1] // 2))
            for (name, length), row in zip(ids, coverage * scale.repeat(2)):
                print(tag + name, length, format(row[::2].sum(), ".7g"),
                      *(format(x, ".7g") for x in row), sep="\t", file=out)
    (dst / "bams").write_text("-\n")
    print(len(ids) * args.count, "contigs", sum(int(v[1]) for v in ids) * args.count, "bp")


def zero(args):
    rows = (args.source / "depth.tsv").read_text().splitlines()
    with args.output.open("w") as f:
        print("contigName", "contigLen", "totalAvgDepth", "zero.bam", "zero.bam-var", sep="\t", file=f)
        for row in rows[1:]:
            print(*row.split("\t")[:2], 0, 0, 0, sep="\t", file=f)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True)
    frag = sub.add_parser("fragment")
    frag.add_argument("--source", type=Path, default=Path("../dev/mini"))
    frag.add_argument("--output", type=Path, required=True)
    frag.add_argument("--lengths", nargs=2, type=int, default=(1400, 7600))
    frag.set_defaults(action=fragment)
    copy = sub.add_parser("copies")
    copy.add_argument("--source", type=Path, required=True)
    copy.add_argument("--output", type=Path, required=True)
    copy.add_argument("--count", type=int, default=400)
    copy.add_argument("--seed", type=int, default=345690)
    copy.add_argument("--spread", type=float, default=1.45)
    copy.set_defaults(action=copies)
    coverage = sub.add_parser("zero")
    coverage.add_argument("--source", type=Path, required=True)
    coverage.add_argument("--output", type=Path, required=True)
    coverage.set_defaults(action=zero)
    args = parser.parse_args()
    args.action(args)


if __name__ == "__main__":
    main()
