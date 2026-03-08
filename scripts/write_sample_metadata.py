#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def fasta_stats(path: Path) -> tuple[int, int, int, int]:
    lengths: list[int] = []
    cur = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    lengths.append(cur)
                    cur = 0
            else:
                cur += len(line.strip())
    if cur:
        lengths.append(cur)
    lengths.sort(reverse=True)
    total = sum(lengths)
    acc = 0
    n50 = 0
    for length in lengths:
        acc += length
        if acc >= total / 2:
            n50 = length
            break
    return len(lengths), total, n50, lengths[0]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Write sample assembly metadata")
    p.add_argument("--out", required=True, help="Output TSV")
    p.add_argument("samples", nargs="+", help="label=path pairs")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["sample", "contigs", "genome_size_bp", "n50_bp", "max_contig_bp"])
        for item in args.samples:
            label, raw_path = item.split("=", 1)
            contigs, total, n50, max_contig = fasta_stats(Path(raw_path))
            writer.writerow([label, contigs, total, n50, max_contig])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
