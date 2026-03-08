#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import statistics
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
import shutil


@dataclass
class LocusSeq:
    label: str
    locus: str
    seq_id: str
    seq: str
    source: str


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Process BUSCO result folders into candidate loci and trees")
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--presence-threshold", type=float, default=0.8)
    p.add_argument("--max-loci", type=int, default=5)
    p.add_argument("--cpu", type=int, default=4)
    return p.parse_args()


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    seq: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def busco_seq_dir(label_dir: Path) -> Path | None:
    runs = sorted(label_dir.glob("run_*"))
    if not runs:
        return None
    seq_dir = runs[0] / "busco_sequences"
    return seq_dir if seq_dir.exists() else None


def collect_sequences(raw_dir: Path) -> tuple[dict[str, dict[str, list[LocusSeq]]], list[str]]:
    data: dict[str, dict[str, list[LocusSeq]]] = defaultdict(lambda: defaultdict(list))
    labels: list[str] = []
    for label_dir in sorted(p for p in raw_dir.iterdir() if p.is_dir()):
        label = label_dir.name
        labels.append(label)
        seq_dir = busco_seq_dir(label_dir)
        if seq_dir is None:
            continue
        for sub in ["single_copy_busco_sequences", "multi_copy_busco_sequences"]:
            subdir = seq_dir / sub
            if not subdir.exists():
                continue
            for faa in sorted(subdir.glob("*.faa")):
                locus = faa.stem
                for seq_id, seq in read_fasta(faa):
                    data[locus][label].append(
                        LocusSeq(
                            label=label,
                            locus=locus,
                            seq_id=seq_id,
                            seq=seq.rstrip("*"),
                            source="single" if "single" in sub else "multi",
                        )
                    )
    return data, labels


def choose_candidate_loci(data: dict[str, dict[str, list[LocusSeq]]], labels: list[str], presence_threshold: float) -> list[dict[str, object]]:
    candidates: list[dict[str, object]] = []
    required = math_ceil(len(labels) * presence_threshold)
    for locus, per_label in data.items():
        present = sum(1 for label in labels if per_label.get(label))
        c43_count = len(per_label.get("C43", []))
        c48_count = len(per_label.get("C48", []))
        if not per_label.get("C43") or not per_label.get("C48"):
            continue
        if max(c43_count, c48_count) < 2:
            continue
        if present < required:
            continue
        lengths = [len(rec.seq) for recs in per_label.values() for rec in recs]
        median_len = statistics.median(lengths)
        if median_len <= 0:
            continue
        bad = False
        for recs in per_label.values():
            for rec in recs:
                if "X" in rec.seq or len(rec.seq) < 0.5 * median_len or len(rec.seq) > 1.5 * median_len:
                    bad = True
                    break
            if bad:
                break
        if bad:
            continue
        candidates.append(
            {
                "locus": locus,
                "present_labels": present,
                "c43_copy_count": c43_count,
                "c48_copy_count": c48_count,
                "median_protein_len": int(median_len),
            }
        )
    candidates.sort(
        key=lambda r: (
            abs(int(r["c43_copy_count"]) - 2) + abs(int(r["c48_copy_count"]) - 2),
            abs(int(r["c43_copy_count"]) - int(r["c48_copy_count"])),
            -int(r["present_labels"]),
            r["locus"],
        )
    )
    return candidates


def math_ceil(x: float) -> int:
    return int(-(-x // 1))


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def align_and_tree(locus: str, seqs: list[LocusSeq], outdir: Path, cpu: int) -> tuple[Path, Path]:
    mafft_bin = shutil.which("mafft") or "/opt/homebrew/bin/mafft"
    iqtree_bin = shutil.which("iqtree2") or shutil.which("iqtree") or str(Path.home() / ".local/bin/iqtree2")
    locus_dir = outdir / "loci" / locus
    locus_dir.mkdir(parents=True, exist_ok=True)
    faa = locus_dir / f"{locus}.faa"
    aligned = locus_dir / f"{locus}.aligned.fa"
    prefix = locus_dir / locus
    label_map = locus_dir / f"{locus}.label_map.tsv"
    per_label_index: dict[str, int] = defaultdict(int)
    with open(faa, "w") as fh:
        with open(label_map, "w", newline="") as map_fh:
            writer = csv.writer(map_fh, delimiter="\t")
            writer.writerow(["short_label", "full_label"])
            for rec in seqs:
                per_label_index[rec.label] += 1
                short = f"{rec.label}_copy{per_label_index[rec.label]}"
                full = f"{rec.label}|{rec.seq_id}|{rec.source}"
                writer.writerow([short, full])
                fh.write(f">{short}\n{rec.seq}\n")
    with open(aligned, "w") as out_fh:
        subprocess.run([mafft_bin, "--quiet", "--thread", "1", str(faa)], check=True, stdout=out_fh)
    subprocess.run(
        [
            iqtree_bin,
            "-s",
            str(aligned),
            "-m",
            "MFP",
            "-bb",
            "1000",
            "-alrt",
            "1000",
            "-nt",
            str(cpu),
            "-pre",
            str(prefix),
        ],
        check=True,
    )
    return aligned, prefix.with_suffix(".treefile")


def main() -> int:
    args = parse_args()
    raw_dir = Path(args.raw_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    data, labels = collect_sequences(raw_dir)
    presence_rows = []
    for locus, per_label in sorted(data.items()):
        row = {"locus": locus}
        for label in labels:
            row[label] = len(per_label.get(label, []))
        presence_rows.append(row)
    write_tsv(outdir / "busco_presence_summary.tsv", presence_rows, ["locus", *labels])
    candidates = choose_candidate_loci(data, labels, args.presence_threshold)
    write_tsv(
        outdir / "busco_candidate_loci.tsv",
        candidates,
        ["locus", "present_labels", "c43_copy_count", "c48_copy_count", "median_protein_len"],
    )
    chosen = candidates[: args.max_loci]
    tree_rows = []
    for row in chosen:
        locus = str(row["locus"])
        seqs = [rec for label in labels for rec in data[locus].get(label, [])]
        aligned, tree = align_and_tree(locus, seqs, outdir, args.cpu)
        tree_rows.append(
            {
                "locus": locus,
                "aligned_fasta": aligned,
                "treefile": tree,
                "present_labels": row["present_labels"],
                "c43_copy_count": row["c43_copy_count"],
                "c48_copy_count": row["c48_copy_count"],
            }
        )
    write_tsv(
        outdir / "busco_tree_manifest.tsv",
        tree_rows,
        ["locus", "aligned_fasta", "treefile", "present_labels", "c43_copy_count", "c48_copy_count"],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
