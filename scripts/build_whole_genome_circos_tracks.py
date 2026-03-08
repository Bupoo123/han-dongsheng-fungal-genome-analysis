#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")
DEFAULT_MANIFEST = ROOT / "output/analysis/whole_genome_circos/metadata/sample_inputs.tsv"
DEFAULT_OUTDIR = ROOT / "output/analysis/whole_genome_circos/tracks"


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default=str(DEFAULT_MANIFEST))
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR))
    ap.add_argument("--window-size", type=int, default=10_000)
    ap.add_argument("--min-contig-bp", type=int, default=100_000)
    ap.add_argument("--sample", action="append", dest="samples")
    return ap.parse_args()


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path: Path) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    seqid = None
    with path.open() as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                seqid = line[1:].split()[0]
                sequences[seqid] = []
                continue
            if seqid is None:
                raise ValueError(f"FASTA sequence data found before header in {path}")
            sequences[seqid].append(line.upper())
    return {seqid: "".join(parts) for seqid, parts in sequences.items()}


def read_gene_intervals(path: Path) -> dict[str, list[tuple[int, int]]]:
    genes: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with path.open() as fh:
        for raw in fh:
            if not raw.strip() or raw.startswith("#"):
                continue
            cols = raw.rstrip("\n").split("\t")
            if len(cols) != 9 or cols[2] != "gene":
                continue
            genes[cols[0]].append((int(cols[3]), int(cols[4])))
    for seqid in genes:
        genes[seqid].sort()
    return genes


def gc_fraction(seq: str) -> float:
    if not seq:
        return 0.0
    gc = sum(1 for base in seq if base in {"G", "C"})
    atgc = sum(1 for base in seq if base in {"A", "T", "G", "C"})
    if atgc == 0:
        return 0.0
    return gc / atgc


def build_rows(
    sample: str,
    fasta_path: Path,
    gff_path: Path,
    window_size: int,
    min_contig_bp: int,
) -> list[dict[str, str]]:
    sequences = read_fasta(fasta_path)
    genes = read_gene_intervals(gff_path)
    retained = sorted(
        ((seqid, seq) for seqid, seq in sequences.items() if len(seq) >= min_contig_bp),
        key=lambda item: (-len(item[1]), item[0]),
    )

    rows: list[dict[str, str]] = []
    for contig_rank, (seqid, seq) in enumerate(retained, start=1):
        windows = [0] * ((len(seq) + window_size - 1) // window_size)
        for start, end in genes.get(seqid, []):
            first = max(0, (start - 1) // window_size)
            last = max(0, (end - 1) // window_size)
            for idx in range(first, min(last + 1, len(windows))):
                windows[idx] += 1

        for idx in range(len(windows)):
            start = idx * window_size + 1
            end = min((idx + 1) * window_size, len(seq))
            seq_window = seq[start - 1 : end]
            rows.append(
                {
                    "sample": sample,
                    "seqid": seqid,
                    "contig_rank": str(contig_rank),
                    "contig_length": str(len(seq)),
                    "start": str(start),
                    "end": str(end),
                    "window_bp": str(end - start + 1),
                    "gene_density": str(windows[idx]),
                    "gc_fraction": f"{gc_fraction(seq_window):.6f}",
                }
            )
    return rows


def write_rows(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "sample",
        "seqid",
        "contig_rank",
        "contig_length",
        "start",
        "end",
        "window_bp",
        "gene_density",
        "gc_fraction",
    ]
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    manifest_rows = read_manifest(Path(args.manifest))
    chosen = set(args.samples or [])

    for row in manifest_rows:
        sample = row["sample"]
        if chosen and sample not in chosen:
            continue
        fasta_path = Path(row["assembly_fasta"])
        gff_path = Path(row["annotation_gff"])
        out_path = Path(args.outdir) / f"{sample}.windows.tsv"
        rows = build_rows(sample, fasta_path, gff_path, args.window_size, args.min_contig_bp)
        write_rows(out_path, rows)
        print(f"{sample}\t{len(rows)}\t{out_path}")


if __name__ == "__main__":
    main()
