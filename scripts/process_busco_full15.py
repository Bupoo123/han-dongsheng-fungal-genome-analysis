#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import statistics
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
import re
import shutil

from Bio import Phylo


@dataclass
class LocusSeq:
    label: str
    locus: str
    seq_id: str
    seq: str
    source: str


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Process full BUSCO result set and build ranked locus trees")
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--main-labels", required=True, help="Comma-separated labels for client-facing tree subset")
    p.add_argument("--alatus-refs", required=True, help="Comma-separated A. latus reference labels")
    p.add_argument("--outgroups", required=True, help="Comma-separated outgroup labels")
    p.add_argument("--min-ref-present", type=int, default=12)
    p.add_argument("--prefilter-count", type=int, default=12)
    p.add_argument("--final-count", type=int, default=5)
    p.add_argument("--main-count", type=int, default=3)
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
    if not (runs[0] / "short_summary.txt").exists():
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


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def top_two_by_length(recs: list[LocusSeq]) -> list[LocusSeq]:
    return sorted(recs, key=lambda r: len(r.seq), reverse=True)[:2]


def locus_passes(
    locus: str,
    per_label: dict[str, list[LocusSeq]],
    alatus_refs: list[str],
    outgroups: list[str],
    min_ref_present: int,
) -> dict[str, object] | None:
    if len(top_two_by_length(per_label.get("C43", []))) < 2:
        return None
    if len(top_two_by_length(per_label.get("C48", []))) < 2:
        return None

    flattened = [rec for recs in per_label.values() for rec in top_two_by_length(recs)]
    if not flattened:
        return None
    lengths = [len(rec.seq) for rec in flattened]
    median_len = statistics.median(lengths)
    if median_len <= 0:
        return None
    for rec in flattened:
        if "X" in rec.seq:
            return None
        if len(rec.seq) < 0.6 * median_len or len(rec.seq) > 1.4 * median_len:
            return None

    alatus_present = sum(1 for label in alatus_refs if top_two_by_length(per_label.get(label, [])))
    outgroup_present = sum(1 for label in outgroups if top_two_by_length(per_label.get(label, [])))
    if alatus_present < min_ref_present:
        return None
    if outgroup_present < 1:
        return None

    return {
        "locus": locus,
        "alatus_ref_present": alatus_present,
        "outgroup_present": outgroup_present,
        "c43_copy_count": len(top_two_by_length(per_label.get("C43", []))),
        "c48_copy_count": len(top_two_by_length(per_label.get("C48", []))),
        "median_protein_len": int(median_len),
        "total_labels_present": sum(1 for recs in per_label.values() if top_two_by_length(recs)),
    }


def prefilter_candidates(
    data: dict[str, dict[str, list[LocusSeq]]],
    alatus_refs: list[str],
    outgroups: list[str],
    min_ref_present: int,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for locus, per_label in sorted(data.items()):
        row = locus_passes(locus, per_label, alatus_refs, outgroups, min_ref_present)
        if row is not None:
            rows.append(row)
    rows.sort(
        key=lambda r: (
            -int(r["alatus_ref_present"]),
            -int(r["outgroup_present"]),
            -int(r["total_labels_present"]),
            r["locus"],
        )
    )
    for idx, row in enumerate(rows, start=1):
        row["prefilter_rank"] = idx
    return rows


def align_and_tree(locus: str, seqs: list[LocusSeq], outdir: Path, cpu: int) -> tuple[Path, Path, Path]:
    mafft_bin = shutil.which("mafft") or "/opt/homebrew/bin/mafft"
    iqtree_bin = shutil.which("iqtree2") or shutil.which("iqtree") or str(Path.home() / ".local/bin/iqtree2")
    locus_dir = outdir / "loci" / locus
    locus_dir.mkdir(parents=True, exist_ok=True)
    faa = locus_dir / f"{locus}.faa"
    aligned = locus_dir / f"{locus}.aligned.fa"
    prefix = locus_dir / locus
    label_map = locus_dir / f"{locus}.label_map.tsv"
    per_label_index: dict[str, int] = defaultdict(int)
    with open(faa, "w") as fh, open(label_map, "w", newline="") as map_fh:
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
            "-redo",
            "-pre",
            str(prefix),
        ],
        check=True,
    )
    return aligned, prefix.with_suffix(".treefile"), label_map


def support_stats(treefile: Path) -> tuple[float, float]:
    nwk = treefile.read_text().strip()
    nwk = re.sub(r"\)(\d+(?:\.\d+)?)/(\d+(?:\.\d+)?):", r")\2:", nwk)
    tree = Phylo.read(__import__("io").StringIO(nwk), "newick")
    supports = []
    for clade in tree.find_clades():
        if clade.is_terminal():
            continue
        conf = getattr(clade, "confidence", None)
        if conf is None:
            continue
        try:
            supports.append(float(conf))
        except Exception:
            continue
    if not supports:
        return 0.0, 0.0
    return round(sum(supports) / len(supports), 2), round(max(supports), 2)


def subset_sequences(
    per_label: dict[str, list[LocusSeq]],
    include_labels: list[str],
) -> list[LocusSeq]:
    seqs: list[LocusSeq] = []
    for label in include_labels:
        seqs.extend(top_two_by_length(per_label.get(label, [])))
    return seqs


def main() -> int:
    args = parse_args()
    raw_dir = Path(args.raw_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    main_labels = [x for x in args.main_labels.split(",") if x]
    alatus_refs = [x for x in args.alatus_refs.split(",") if x]
    outgroups = [x for x in args.outgroups.split(",") if x]
    extended_labels = ["C43", "C48", *alatus_refs, *outgroups]

    data, labels = collect_sequences(raw_dir)
    rows = []
    for locus, per_label in sorted(data.items()):
        row = {"locus": locus}
        for label in labels:
            row[label] = len(top_two_by_length(per_label.get(label, [])))
        rows.append(row)
    write_tsv(outdir / "busco_presence_summary.tsv", rows, ["locus", *labels])

    candidates = prefilter_candidates(data, alatus_refs, outgroups, args.min_ref_present)
    write_tsv(
        outdir / "busco_candidate_loci.tsv",
        candidates,
        [
            "locus",
            "prefilter_rank",
            "alatus_ref_present",
            "outgroup_present",
            "c43_copy_count",
            "c48_copy_count",
            "median_protein_len",
            "total_labels_present",
        ],
    )

    preselected = candidates[: args.prefilter_count]
    ranking_rows: list[dict[str, object]] = []
    for row in preselected:
        locus = str(row["locus"])
        seqs = subset_sequences(data[locus], extended_labels)
        aligned, treefile, label_map = align_and_tree(locus, seqs, outdir / "extended_build", args.cpu)
        mean_support, max_support = support_stats(treefile)
        terminal_count = len(seqs)
        final_score = (
            int(row["alatus_ref_present"]) * 10
            + int(row["outgroup_present"]) * 3
            + int(row["c43_copy_count"]) * 4
            + int(row["c48_copy_count"]) * 4
            + mean_support / 20.0
        )
        ranking_rows.append(
            {
                **row,
                "extended_aligned_fasta": aligned,
                "extended_treefile": treefile,
                "extended_label_map": label_map,
                "mean_support": mean_support,
                "max_support": max_support,
                "terminal_count": terminal_count,
                "final_score": round(final_score, 2),
            }
        )

    ranking_rows.sort(
        key=lambda r: (
            -float(r["final_score"]),
            -float(r["mean_support"]),
            -int(r["alatus_ref_present"]),
            r["locus"],
        )
    )
    for idx, row in enumerate(ranking_rows, start=1):
        row["final_rank"] = idx
        row["selected_extended"] = "yes" if idx <= args.final_count else "no"
        row["selected_main"] = "yes" if idx <= args.main_count else "no"

    write_tsv(
        outdir / "busco_locus_ranking.tsv",
        ranking_rows,
        [
            "locus",
            "prefilter_rank",
            "final_rank",
            "alatus_ref_present",
            "outgroup_present",
            "c43_copy_count",
            "c48_copy_count",
            "median_protein_len",
            "total_labels_present",
            "mean_support",
            "max_support",
            "terminal_count",
            "final_score",
            "selected_main",
            "selected_extended",
            "extended_aligned_fasta",
            "extended_treefile",
            "extended_label_map",
        ],
    )

    main_manifest: list[dict[str, object]] = []
    extended_manifest: list[dict[str, object]] = []
    for row in ranking_rows[: args.final_count]:
        locus = str(row["locus"])
        ext_tree = Path(str(row["extended_treefile"]))
        ext_aln = Path(str(row["extended_aligned_fasta"]))
        ext_map = Path(str(row["extended_label_map"]))
        extended_manifest.append(
            {
                "locus": locus,
                "aligned_fasta": ext_aln,
                "treefile": ext_tree,
                "label_map": ext_map,
                "mode": "extended",
                "final_rank": row["final_rank"],
            }
        )
        if row["selected_main"] == "yes":
            seqs = subset_sequences(data[locus], main_labels)
            aligned, treefile, label_map = align_and_tree(locus, seqs, outdir / "main_build", args.cpu)
            main_manifest.append(
                {
                    "locus": locus,
                    "aligned_fasta": aligned,
                    "treefile": treefile,
                    "label_map": label_map,
                    "mode": "main",
                    "final_rank": row["final_rank"],
                }
            )

    write_tsv(outdir / "main_busco_tree_manifest.tsv", main_manifest, ["locus", "aligned_fasta", "treefile", "label_map", "mode", "final_rank"])
    write_tsv(outdir / "extended_busco_tree_manifest.tsv", extended_manifest, ["locus", "aligned_fasta", "treefile", "label_map", "mode", "final_rank"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
