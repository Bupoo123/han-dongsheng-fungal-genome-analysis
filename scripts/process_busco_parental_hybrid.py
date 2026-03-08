#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
import shutil
import statistics
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from Bio import Phylo
from ete3 import Tree

from analyze_c43_c48_targets import choose_hits, parse_miniprot, read_fasta


MINIPROT_BIN = shutil.which("miniprot") or str(Path.home() / ".local/micromamba/envs/a_latus_analysis/bin/miniprot")
MAFFT_BIN = shutil.which("mafft") or "/opt/homebrew/bin/mafft"
IQTREE_BIN = shutil.which("iqtree2") or shutil.which("iqtree") or str(Path.home() / ".local/micromamba/envs/a_latus_analysis/bin/iqtree")


@dataclass
class SeqRecord:
    label: str
    role: str
    seq_id: str
    seq: str
    source: str


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build parent-oriented BUSCO single-gene trees for A. latus hybrid proof")
    p.add_argument("--candidate-table", required=True)
    p.add_argument("--reference-set", required=True)
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--main-labels", required=True)
    p.add_argument("--extended-labels", required=True)
    p.add_argument("--prefilter-count", type=int, default=12)
    p.add_argument("--final-count", type=int, default=5)
    p.add_argument("--main-count", type=int, default=3)
    p.add_argument("--cpu", type=int, default=4)
    return p.parse_args()


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def busco_seq_dirs(label_dir: Path) -> list[Path]:
    runs = sorted(label_dir.glob("run_*"))
    result: list[Path] = []
    for run in runs:
        if not (run / "short_summary.txt").exists():
            continue
        seq_dir = run / "busco_sequences"
        if seq_dir.exists():
            result.append(seq_dir)
    return result


def load_busco_sequences(raw_dir: Path, label: str, locus: str, role: str) -> list[SeqRecord]:
    label_dir = raw_dir / label
    records: list[SeqRecord] = []
    if not label_dir.exists():
        return records
    for seq_dir in busco_seq_dirs(label_dir):
        for sub in ["multi_copy_busco_sequences", "single_copy_busco_sequences"]:
            faa = seq_dir / sub / f"{locus}.faa"
            if not faa.exists():
                continue
            for seq_id, seq in read_fasta(faa).items():
                records.append(SeqRecord(label, role, seq_id, seq.rstrip("*"), "busco_multi" if "multi" in sub else "busco_single"))
    # Keep order stable and prefer longer sequences.
    dedup: dict[tuple[str, str], SeqRecord] = {}
    for rec in sorted(records, key=lambda x: len(x.seq), reverse=True):
        dedup.setdefault((rec.label, rec.seq_id), rec)
    return list(dedup.values())


def top_n_records(records: list[SeqRecord], max_n: int) -> list[SeqRecord]:
    return sorted(records, key=lambda r: len(r.seq), reverse=True)[:max_n]


def overlap(a: tuple[str, int, int], b: tuple[str, int, int]) -> bool:
    if a[0] != b[0]:
        return False
    return not (a[2] < b[1] or b[2] < a[1])


def collect_queries(raw_dir: Path, locus: str) -> list[tuple[str, str]]:
    for label in ["GCA_013305935.1", "C43", "C48"]:
        recs = top_n_records(load_busco_sequences(raw_dir, label, locus, "sample"), 2)
        if len(recs) >= 2:
            return [(f"{label}_copy1", recs[0].seq), (f"{label}_copy2", recs[1].seq)]
    raise RuntimeError(f"No two hybrid queries found for {locus}")


def map_targeted_locus(
    locus: str,
    label: str,
    role: str,
    genome_fa: Path,
    queries: list[tuple[str, str]],
    locus_dir: Path,
    max_hits: int,
) -> list[SeqRecord]:
    target_dir = locus_dir / "targets"
    target_dir.mkdir(parents=True, exist_ok=True)
    all_hits = []
    used: list[tuple[str, int, int]] = []
    for idx, (query_label, query_seq) in enumerate(queries, start=1):
        query_fa = target_dir / f"{label}.query{idx}.fa"
        out_txt = target_dir / f"{label}.query{idx}.miniprot.txt"
        query_fa.write_text(f">{query_label}\n{query_seq}\n")
        with open(out_txt, "w") as out_fh:
            subprocess.run(
                [
                    MINIPROT_BIN,
                    "--gff",
                    "--aln",
                    "--trans",
                    "--outs",
                    "0.55",
                    "--outn",
                    "12",
                    str(genome_fa),
                    str(query_fa),
                ],
                check=True,
                stdout=out_fh,
            )
        hits = choose_hits(parse_miniprot(out_txt, label, locus), top_n=8, min_cov=0.45, min_ident=0.45)
        all_hits.extend(hits)
    picked: list[SeqRecord] = []
    all_hits.sort(key=lambda h: (-h.coverage, -h.identity, -h.score, h.rank))
    for hit in all_hits:
        region = (hit.contig, min(hit.start, hit.end), max(hit.start, hit.end))
        if any(overlap(region, prev) for prev in used):
            continue
        used.append(region)
        picked.append(SeqRecord(label, role, f"{hit.reference_id}|{hit.contig}:{hit.start}-{hit.end}", hit.protein.rstrip("*"), "targeted_miniprot"))
        if len(picked) >= max_hits:
            break
    return picked


def clean_newick(text: str) -> str:
    return re.sub(r"\)(\d+(?:\.\d+)?)/(\d+(?:\.\d+)?):", r")\2:", text.strip())


def support_stats(treefile: Path) -> tuple[float, float]:
    tree = Phylo.read(__import__("io").StringIO(clean_newick(treefile.read_text())), "newick")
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
            pass
    if not supports:
        return 0.0, 0.0
    return round(sum(supports) / len(supports), 2), round(max(supports), 2)


def validate_lengths(records: list[SeqRecord]) -> tuple[bool, int]:
    lengths = [len(r.seq) for r in records]
    if not lengths:
        return False, 0
    median_len = int(statistics.median(lengths))
    for rec in records:
        if "X" in rec.seq:
            return False, median_len
        if len(rec.seq) < 0.6 * median_len or len(rec.seq) > 1.4 * median_len:
            return False, median_len
    return True, median_len


def role_bucket(role: str) -> str:
    if role == "parent_spinulosporus":
        return "spin"
    if role == "parent_quadrilineatus":
        return "quad"
    if role == "nidulans_background":
        return "nid"
    if role == "hybrid_control":
        return "hybrid_control"
    if role == "sample":
        return "sample"
    return "other"


def assignment_for_leaf(tree: Tree, leaf_name: str, role_map: dict[str, str]) -> tuple[str, str, float, float]:
    candidates = []
    for other in tree.iter_leaf_names():
        if other == leaf_name:
            continue
        bucket = role_bucket(role_map.get(other, "other"))
        if bucket not in {"spin", "quad"}:
            continue
        candidates.append((tree.get_distance(leaf_name, other), bucket, other))
    if not candidates:
        return "ambiguous", "", 0.0, 0.0
    candidates.sort(key=lambda x: x[0])
    nearest_leaf = candidates[0][2]
    nearest_distance = float(candidates[0][0])
    by_group = {}
    for grp in ["spin", "quad"]:
        grp_d = [dist for dist, bucket, _ in candidates if bucket == grp]
        by_group[grp] = grp_d[0] if grp_d else 1e9
    top3 = candidates[:3]
    counts = Counter(bucket for _, bucket, _ in top3)
    if len(counts) == 1:
        return next(iter(counts)), nearest_leaf, by_group["spin"], by_group["quad"]
    if counts["spin"] >= 2 and by_group["spin"] < by_group["quad"] * 0.95:
        return "spin", nearest_leaf, by_group["spin"], by_group["quad"]
    if counts["quad"] >= 2 and by_group["quad"] < by_group["spin"] * 0.95:
        return "quad", nearest_leaf, by_group["spin"], by_group["quad"]
    if by_group["spin"] < by_group["quad"] * 0.8:
        return "spin", nearest_leaf, by_group["spin"], by_group["quad"]
    if by_group["quad"] < by_group["spin"] * 0.8:
        return "quad", nearest_leaf, by_group["spin"], by_group["quad"]
    return "ambiguous", nearest_leaf, by_group["spin"], by_group["quad"]


def split_ok(assign1: str, assign2: str) -> bool:
    return {assign1, assign2} == {"spin", "quad"}


def normalize_assignment(text: str) -> str:
    if text.startswith("spinulosporus-like"):
        return "spin"
    if text.startswith("quadrilineatus-like"):
        return "quad"
    return text


def align_and_tree(records: list[SeqRecord], outdir: Path, locus: str, cpu: int) -> tuple[Path, Path, Path, dict[str, str]]:
    locus_dir = outdir / "loci" / locus
    locus_dir.mkdir(parents=True, exist_ok=True)
    faa = locus_dir / f"{locus}.faa"
    aligned = locus_dir / f"{locus}.aligned.fa"
    label_map_path = locus_dir / f"{locus}.label_map.tsv"
    prefix = locus_dir / locus
    role_map: dict[str, str] = {}
    per_label_index: dict[str, int] = defaultdict(int)
    with open(faa, "w") as seq_fh, open(label_map_path, "w", newline="") as map_fh:
        writer = csv.writer(map_fh, delimiter="\t")
        writer.writerow(["short_label", "full_label", "role"])
        for rec in records:
            per_label_index[rec.label] += 1
            short = f"{rec.label}_copy{per_label_index[rec.label]}"
            role_map[short] = rec.role
            writer.writerow([short, f"{rec.label}|{rec.seq_id}|{rec.source}", rec.role])
            seq_fh.write(f">{short}\n{rec.seq}\n")
    with open(aligned, "w") as out_fh:
        subprocess.run([MAFFT_BIN, "--quiet", "--thread", "1", str(faa)], check=True, stdout=out_fh)
    subprocess.run(
        [
            IQTREE_BIN,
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
    return aligned, prefix.with_suffix(".treefile"), label_map_path, role_map


def manifest_rows_from_ranking(ranking: list[dict[str, object]], count: int, mode: str) -> list[dict[str, object]]:
    rows = []
    for row in ranking[:count]:
        rows.append(
            {
                "locus": row["locus"],
                "aligned_fasta": row[f"{mode}_aligned_fasta"],
                "treefile": row[f"{mode}_treefile"],
                "label_map": row[f"{mode}_label_map"],
                "mode": mode,
                "final_rank": row["final_rank"],
            }
        )
    return rows


def main() -> int:
    args = parse_args()
    raw_dir = Path(args.raw_dir)
    outdir = Path(args.outdir)
    main_build = outdir / "main_build"
    extended_build = outdir / "extended_build"
    main_build.mkdir(parents=True, exist_ok=True)
    extended_build.mkdir(parents=True, exist_ok=True)

    candidate_df = pd.read_csv(args.candidate_table, sep="\t")
    refs = pd.read_csv(args.reference_set, sep="\t")
    ref_map = {str(r["assembly_accession"]): r for _, r in refs.iterrows()}
    main_labels = [x for x in args.main_labels.split(",") if x]
    extended_labels = [x for x in args.extended_labels.split(",") if x]
    target_loci = candidate_df.sort_values([c for c in ["final_rank", "prefilter_rank", "locus"] if c in candidate_df.columns]).head(args.prefilter_count)["locus"].astype(str).tolist()

    ranking_rows: list[dict[str, object]] = []
    assignment_rows: list[dict[str, object]] = []

    # Mirror existing BUSCO raw dirs into the new parental raw tree for traceability.
    parental_raw = outdir / "raw"
    parental_raw.mkdir(parents=True, exist_ok=True)
    for label in refs["assembly_accession"].astype(str):
        src = raw_dir / label
        dst = parental_raw / label
        if src.exists() and not dst.exists():
            dst.symlink_to(src.resolve(), target_is_directory=True)

    for locus in target_loci:
        locus_dir = extended_build / "loci" / locus
        locus_dir.mkdir(parents=True, exist_ok=True)
        queries = collect_queries(raw_dir, locus)
        ext_records: list[SeqRecord] = []
        main_records: list[SeqRecord] = []
        label_counts = defaultdict(int)
        pure_spin = set()
        pure_quad = set()
        pure_nid = set()

        for label in extended_labels:
            meta = ref_map[label]
            role = str(meta["role"])
            max_n = 2 if label in {"C43", "C48", "GCA_013305935.1", "GCA_013305975.1", "GCA_013305995.1"} else 1
            recs = top_n_records(load_busco_sequences(raw_dir, label, locus, role), max_n)
            if not recs and Path(str(meta["fasta_path"])).exists():
                recs = map_targeted_locus(locus, label, role, Path(str(meta["fasta_path"])), queries, locus_dir, max_hits=max_n)
            if not recs:
                continue
            ext_records.extend(recs)
            label_counts[label] = len(recs)
            if role == "parent_spinulosporus":
                pure_spin.add(label)
            elif role == "parent_quadrilineatus":
                pure_quad.add(label)
            elif role == "nidulans_background":
                pure_nid.add(label)
            if label in main_labels:
                main_records.extend(recs)

        c43_n = sum(1 for r in ext_records if r.label == "C43")
        c48_n = sum(1 for r in ext_records if r.label == "C48")
        mo_n = sum(1 for r in ext_records if r.label == "GCA_013305935.1")
        spin_present = len({r.label for r in ext_records if r.role == "parent_spinulosporus"})
        quad_present = len({r.label for r in ext_records if r.role == "parent_quadrilineatus"})
        nid_present = len({r.label for r in ext_records if r.role == "nidulans_background"})
        length_ok, median_len = validate_lengths(ext_records)
        if not (c43_n >= 2 and c48_n >= 2 and mo_n >= 2 and spin_present >= 2 and quad_present >= 2 and nid_present >= 1 and length_ok):
            continue

        ext_aln, ext_tree, ext_map, role_map = align_and_tree(ext_records, extended_build, locus, args.cpu)
        mean_support, max_support = support_stats(ext_tree)
        tree = Tree(clean_newick(ext_tree.read_text()), format=0)

        current_assignments = {"locus": locus, "mean_support": mean_support, "max_support": max_support}
        for tag in ["C43_copy1", "C43_copy2", "C48_copy1", "C48_copy2", "GCA_013305935.1_copy1", "GCA_013305935.1_copy2"]:
            if tag not in role_map:
                current_assignments[f"{tag}_assignment"] = "missing"
                current_assignments[f"{tag}_nearest"] = ""
            else:
                assignment, nearest_leaf, spin_d, quad_d = assignment_for_leaf(tree, tag, role_map)
                current_assignments[f"{tag}_assignment"] = {
                    "spin": "spinulosporus-like",
                    "quad": "quadrilineatus-like",
                    "ambiguous": "ambiguous",
                }[assignment]
                current_assignments[f"{tag}_nearest"] = nearest_leaf
                current_assignments[f"{tag}_spin_distance"] = round(spin_d, 4)
                current_assignments[f"{tag}_quad_distance"] = round(quad_d, 4)

        c43_split = split_ok(
            normalize_assignment(current_assignments.get("C43_copy1_assignment", "")),
            normalize_assignment(current_assignments.get("C43_copy2_assignment", "")),
        )
        c48_split = split_ok(
            normalize_assignment(current_assignments.get("C48_copy1_assignment", "")),
            normalize_assignment(current_assignments.get("C48_copy2_assignment", "")),
        )
        mo_split = split_ok(
            normalize_assignment(current_assignments.get("GCA_013305935.1_copy1_assignment", "")),
            normalize_assignment(current_assignments.get("GCA_013305935.1_copy2_assignment", "")),
        )
        final_score = round(
            (40 if c43_split else 0)
            + (40 if c48_split else 0)
            + (20 if mo_split else 0)
            + min(spin_present, 3) * 2
            + min(quad_present, 3) * 2
            + min(nid_present, 3) * 1
            + mean_support / 10.0,
            2,
        )

        ranking_rows.append(
            {
                "locus": locus,
                "c43_copy_count": c43_n,
                "c48_copy_count": c48_n,
                "mo46149_copy_count": mo_n,
                "spinulosporus_genomes_present": spin_present,
                "quadrilineatus_genomes_present": quad_present,
                "nidulans_genomes_present": nid_present,
                "median_protein_len": median_len,
                "mean_support": mean_support,
                "max_support": max_support,
                "terminal_count": len(ext_records),
                "c43_split_ok": "yes" if c43_split else "no",
                "c48_split_ok": "yes" if c48_split else "no",
                "mo46149_split_ok": "yes" if mo_split else "no",
                "final_score": final_score,
                "extended_aligned_fasta": ext_aln,
                "extended_treefile": ext_tree,
                "extended_label_map": ext_map,
                **current_assignments,
            }
        )
        assignment_rows.append(
            {
                "locus": locus,
                "C43_copy1_parent": current_assignments.get("C43_copy1_assignment", "missing"),
                "C43_copy2_parent": current_assignments.get("C43_copy2_assignment", "missing"),
                "C48_copy1_parent": current_assignments.get("C48_copy1_assignment", "missing"),
                "C48_copy2_parent": current_assignments.get("C48_copy2_assignment", "missing"),
                "MO46149_copy1_parent": current_assignments.get("GCA_013305935.1_copy1_assignment", "missing"),
                "MO46149_copy2_parent": current_assignments.get("GCA_013305935.1_copy2_assignment", "missing"),
                "mean_support": mean_support,
                "max_support": max_support,
                "conclusion": "双亲本分支支持" if c43_split and c48_split else "仅部分支持",
            }
        )

    ranking_rows.sort(key=lambda r: (-float(r["final_score"]), -float(r["mean_support"]), r["locus"]))
    for idx, row in enumerate(ranking_rows, start=1):
        row["final_rank"] = idx
        row["selected_extended"] = "yes" if idx <= args.final_count else "no"
        row["selected_main"] = "no"

    selected = [r for r in ranking_rows if r["c43_split_ok"] == "yes" and r["c48_split_ok"] == "yes" and float(r["mean_support"]) >= 60]
    if len(selected) < args.main_count:
        selected = [r for r in ranking_rows if r["c43_split_ok"] == "yes" and r["c48_split_ok"] == "yes"]
    selected = selected[: args.main_count]
    selected_loci = {r["locus"] for r in selected}
    for row in ranking_rows:
        if row["locus"] in selected_loci:
            row["selected_main"] = "yes"

    main_manifest = []
    extended_manifest = manifest_rows_from_ranking(ranking_rows, min(args.final_count, len(ranking_rows)), "extended")
    for row in ranking_rows:
        if row["selected_main"] != "yes":
            continue
        locus = str(row["locus"])
        locus_records: list[SeqRecord] = []
        for label in main_labels:
            meta = ref_map[label]
            role = str(meta["role"])
            max_n = 2 if label in {"C43", "C48", "GCA_013305935.1"} else 1
            recs = top_n_records(load_busco_sequences(raw_dir, label, locus, role), max_n)
            if not recs and Path(str(meta["fasta_path"])).exists():
                recs = map_targeted_locus(locus, label, role, Path(str(meta["fasta_path"])), collect_queries(raw_dir, locus), main_build / "loci" / locus, max_hits=max_n)
            locus_records.extend(recs)
        aln, treefile, label_map, _ = align_and_tree(locus_records, main_build, locus, args.cpu)
        row["main_aligned_fasta"] = aln
        row["main_treefile"] = treefile
        row["main_label_map"] = label_map
        main_manifest.append(
            {
                "locus": locus,
                "aligned_fasta": aln,
                "treefile": treefile,
                "label_map": label_map,
                "mode": "main",
                "final_rank": row["final_rank"],
            }
        )

    write_tsv(
        Path("output/analysis/c43_c48/05_tables/busco_parental_locus_ranking.tsv"),
        ranking_rows,
        list(ranking_rows[0].keys()) if ranking_rows else ["locus"],
    )
    write_tsv(
        Path("output/analysis/c43_c48/05_tables/busco_parental_assignment.tsv"),
        assignment_rows,
        list(assignment_rows[0].keys()) if assignment_rows else ["locus"],
    )
    write_tsv(outdir / "main_busco_tree_manifest.tsv", main_manifest, ["locus", "aligned_fasta", "treefile", "label_map", "mode", "final_rank"])
    write_tsv(outdir / "extended_busco_tree_manifest.tsv", extended_manifest, ["locus", "aligned_fasta", "treefile", "label_map", "mode", "final_rank"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
