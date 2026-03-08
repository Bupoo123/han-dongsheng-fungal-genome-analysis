#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")
ANN_DIR = ROOT / "output/analysis/c43_c48/09_heavy_macrosynteny/annotations"
RBBH_DIR = ROOT / "output/analysis/c43_c48/08_synteny_parental/rbbh"
OUT_DIR = ROOT / "output/analysis/c43_c48/09_heavy_macrosynteny/orthology"

SAMPLE_CFG = {
    "C43": {
        "anno": ANN_DIR / "C43.annotation.tsv",
        "forward": RBBH_DIR / "C43_vs_parents.blast.tsv",
        "reverse": RBBH_DIR / "parents_vs_C43.blast.tsv",
    },
    "C48": {
        "anno": ANN_DIR / "C48.annotation.tsv",
        "forward": RBBH_DIR / "C48_vs_parents.blast.tsv",
        "reverse": RBBH_DIR / "parents_vs_C48.blast.tsv",
    },
}

PARENT_ANNO = {
    "SPI": ANN_DIR / "SPI.annotation.tsv",
    "QUA": ANN_DIR / "QUA.annotation.tsv",
}

BLAST_FIELDS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore", "qcovs"]


def parent_from_id(protein_id: str) -> str:
    if protein_id.startswith("SPI__"):
        return "spin-like"
    if protein_id.startswith("QUA__"):
        return "quad-like"
    return "unassigned"


def read_tsv(path: Path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_meta():
    parent_meta = {}
    for path in PARENT_ANNO.values():
        for row in read_tsv(path):
            parent_meta[row["protein_id"]] = row
    return parent_meta


def load_forward_hits(path: Path):
    hits = defaultdict(list)
    with path.open() as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            rec = dict(zip(BLAST_FIELDS, row))
            rec["bitscore"] = float(rec["bitscore"])
            rec["pident"] = float(rec["pident"])
            rec["coverage"] = float(rec["qcovs"])
            rec["parent_group"] = parent_from_id(rec["sseqid"])
            hits[rec["qseqid"]].append(rec)
    for q in hits:
        hits[q].sort(key=lambda r: (r["bitscore"], r["pident"], r["coverage"]), reverse=True)
    return hits


def load_reverse_best(path: Path):
    best = {}
    with path.open() as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            rec = dict(zip(BLAST_FIELDS, row))
            rec["bitscore"] = float(rec["bitscore"])
            rec["pident"] = float(rec["pident"])
            rec["coverage"] = float(rec["qcovs"])
            cur = best.get(rec["qseqid"])
            if cur is None or (rec["bitscore"], rec["pident"], rec["coverage"]) > (cur["bitscore"], cur["pident"], cur["coverage"]):
                best[rec["qseqid"]] = rec
    return best


def top_hit_of_other_parent(hits, best_parent):
    for h in hits:
        if h["parent_group"] != best_parent:
            return h
    return None


def provisional_call(best, second, reverse_best):
    if best is None:
        return "unassigned", "no_hit", 0.0

    parent = best["parent_group"]
    reciprocal = reverse_best.get(best["sseqid"])
    rbh = reciprocal is not None and reciprocal["sseqid"] == best["qseqid"]
    bitscore_gap = best["bitscore"] - (second["bitscore"] if second else 0.0)

    if rbh and best["coverage"] >= 60 and best["pident"] >= 30:
        return parent, "rbh", bitscore_gap
    if best["coverage"] >= 80 and best["pident"] >= 45 and bitscore_gap >= 80:
        return parent, "dominant_hit", bitscore_gap
    return "unassigned", "weak_signal", bitscore_gap


def smooth_rows(rows):
    by_scaffold = defaultdict(list)
    for row in rows:
        by_scaffold[row["sample_contig"]].append(row)

    for scaffold_rows in by_scaffold.values():
        scaffold_rows.sort(key=lambda r: int(r["sample_gene_order"]))
        n = len(scaffold_rows)
        for i, row in enumerate(scaffold_rows):
            if row["strict_parent"] != "unassigned":
                row["display_parent"] = row["strict_parent"]
                row["confidence_reason"] = row["strict_reason"]
                continue

            left = scaffold_rows[max(0, i - 2):i]
            right = scaffold_rows[i + 1:min(n, i + 3)]
            neigh = [r["strict_parent"] for r in left + right if r["strict_parent"] != "unassigned"]
            if len(neigh) >= 2 and len(set(neigh)) == 1:
                row["display_parent"] = neigh[0]
                row["confidence_reason"] = "smoothed_neighborhood"
            else:
                row["display_parent"] = row["best_parent_species"] if row["best_parent_species"] != "unassigned" and row["coverage"] >= 60 else "unassigned"
                row["confidence_reason"] = "best_hit_only" if row["display_parent"] != "unassigned" else row["strict_reason"]

            if row["display_parent"] == "unassigned":
                row["confidence"] = "low"
            elif row["confidence_reason"] == "smoothed_neighborhood":
                row["confidence"] = "medium"
            else:
                row["confidence"] = "low"


def build_rows(sample: str, sample_meta, parent_meta, forward_hits, reverse_best):
    rows = []
    for meta in sorted(sample_meta, key=lambda r: (r["seqid"], int(r["gene_order"]))):
        protein = meta["protein_id"]
        hits = forward_hits.get(protein, [])
        best = hits[0] if hits else None
        second = hits[1] if len(hits) > 1 else None
        alt = top_hit_of_other_parent(hits, best["parent_group"]) if best else None
        strict_parent, strict_reason, bitscore_gap = provisional_call(best, second, reverse_best)

        row = {
            "sample_gene": meta["gene_id"],
            "sample_protein": protein,
            "sample_contig": meta["seqid"],
            "sample_gene_order": int(meta["gene_order"]),
            "sample_start": int(meta["start"]),
            "sample_end": int(meta["end"]),
            "best_parent_gene": best["sseqid"] if best else "",
            "best_parent_species": best["parent_group"] if best else "unassigned",
            "best_parent_contig": parent_meta.get(best["sseqid"], {}).get("seqid", "") if best else "",
            "best_parent_gene_order": parent_meta.get(best["sseqid"], {}).get("gene_order", "") if best else "",
            "best_parent_start": parent_meta.get(best["sseqid"], {}).get("start", "") if best else "",
            "best_parent_end": parent_meta.get(best["sseqid"], {}).get("end", "") if best else "",
            "second_parent_gene": second["sseqid"] if second else "",
            "second_parent_species": second["parent_group"] if second else "unassigned",
            "bitscore": best["bitscore"] if best else 0.0,
            "pident": best["pident"] if best else 0.0,
            "coverage": best["coverage"] if best else 0.0,
            "bitscore_gap": bitscore_gap,
            "other_parent_gene": alt["sseqid"] if alt else "",
            "other_parent_species": alt["parent_group"] if alt else "unassigned",
            "other_parent_bitscore": alt["bitscore"] if alt else 0.0,
            "strict_parent": strict_parent,
            "strict_reason": strict_reason,
            "display_parent": "unassigned",
            "confidence": "high" if strict_parent != "unassigned" else "low",
            "confidence_reason": strict_reason,
        }
        rows.append(row)

    smooth_rows(rows)
    return rows


def write_rows(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "sample_gene", "sample_protein", "sample_contig", "sample_gene_order", "sample_start", "sample_end",
                "best_parent_gene", "best_parent_species", "best_parent_contig", "best_parent_gene_order", "best_parent_start", "best_parent_end",
                "second_parent_gene", "second_parent_species",
                "bitscore", "pident", "coverage", "bitscore_gap",
                "other_parent_gene", "other_parent_species", "other_parent_bitscore",
                "strict_parent", "strict_reason", "display_parent", "confidence", "confidence_reason",
            ],
            delimiter="\t",
        )
        w.writeheader()
        for row in rows:
            w.writerow(row)


def append_summary(summary_path: Path, sample: str, rows):
    mode = "a" if summary_path.exists() else "w"
    with summary_path.open(mode, newline="") as f:
        fieldnames = ["sample", "metric", "value"]
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        if mode == "w":
            w.writeheader()
        strict = Counter(r["strict_parent"] for r in rows)
        display = Counter(r["display_parent"] for r in rows)
        conf = Counter(r["confidence"] for r in rows)
        for metric, value in [
            ("strict_spin_like", strict.get("spin-like", 0)),
            ("strict_quad_like", strict.get("quad-like", 0)),
            ("strict_unassigned", strict.get("unassigned", 0)),
            ("display_spin_like", display.get("spin-like", 0)),
            ("display_quad_like", display.get("quad-like", 0)),
            ("display_unassigned", display.get("unassigned", 0)),
            ("confidence_high", conf.get("high", 0)),
            ("confidence_medium", conf.get("medium", 0)),
            ("confidence_low", conf.get("low", 0)),
        ]:
            w.writerow({"sample": sample, "metric": metric, "value": value})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True, choices=sorted(SAMPLE_CFG))
    args = ap.parse_args()

    cfg = SAMPLE_CFG[args.sample]
    sample_meta = read_tsv(cfg["anno"])
    parent_meta = load_meta()
    forward_hits = load_forward_hits(cfg["forward"])
    reverse_best = load_reverse_best(cfg["reverse"])
    rows = build_rows(args.sample, sample_meta, parent_meta, forward_hits, reverse_best)

    out = OUT_DIR / f"{args.sample}.parent_assignment_heavy.tsv"
    summary = OUT_DIR / "parent_assignment_summary.tsv"
    if summary.exists():
        existing = list(read_tsv(summary))
        existing = [r for r in existing if r["sample"] != args.sample]
        with summary.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["sample", "metric", "value"], delimiter="\t")
            w.writeheader()
            for row in existing:
                w.writerow(row)
    write_rows(out, rows)
    append_summary(summary, args.sample, rows)


if __name__ == "__main__":
    main()
