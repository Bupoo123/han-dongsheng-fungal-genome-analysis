#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")
ORTH_DIR = ROOT / "output/analysis/c43_c48/09_heavy_macrosynteny/orthology"
OUT_DIR = ROOT / "output/analysis/c43_c48/09_heavy_macrosynteny/blocks"


def confidence_score(conf: str) -> float:
    return {"high": 1.0, "medium": 0.7, "low": 0.35}.get(conf, 0.0)


def load_rows(path: Path):
    with path.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for r in rows:
        r["sample_gene_order"] = int(r["sample_gene_order"])
        r["sample_start"] = int(r["sample_start"])
        r["sample_end"] = int(r["sample_end"])
        r["best_parent_gene_order"] = int(r["best_parent_gene_order"]) if r["best_parent_gene_order"] else 0
        r["best_parent_start"] = int(r["best_parent_start"]) if r["best_parent_start"] else 0
        r["best_parent_end"] = int(r["best_parent_end"]) if r["best_parent_end"] else 0
        r["bitscore"] = float(r["bitscore"])
        r["coverage"] = float(r["coverage"])
    return rows


def finalize_block(blocks, sample, block_class, rows):
    if not rows:
        return
    support = round(sum(confidence_score(r["confidence"]) for r in rows) / len(rows), 3)
    parent_counts = Counter(r["best_parent_contig"] for r in rows if r["best_parent_contig"])
    parent_scaffold = parent_counts.most_common(1)[0][0] if parent_counts else ""
    parent_rows = [r for r in rows if r["best_parent_contig"] == parent_scaffold]
    if not parent_rows:
        parent_rows = rows
    parent_orders = [r["best_parent_gene_order"] for r in parent_rows if r["best_parent_gene_order"]]
    direction = "+"
    if len(parent_orders) >= 2 and parent_orders[-1] < parent_orders[0]:
        direction = "-"
    blocks.append({
        "sample": sample,
        "block_id": f"{sample}_{block_class}_{len(blocks)+1:04d}",
        "block_class": block_class,
        "sample_scaffold": rows[0]["sample_contig"],
        "sample_start": rows[0]["sample_start"],
        "sample_end": rows[-1]["sample_end"],
        "parent_group": rows[0]["parent_group"],
        "parent_scaffold": parent_scaffold,
        "parent_start": min((r["best_parent_start"] for r in parent_rows if r["best_parent_start"]), default=0),
        "parent_end": max((r["best_parent_end"] for r in parent_rows if r["best_parent_end"]), default=0),
        "n_genes": len(rows),
        "support_score": support,
        "parent_direction": direction,
    })


def derive(rows, sample, parent_field: str, block_class: str, min_genes: int, max_gap: int, require_same_parent_scaffold: bool = True):
    filtered = []
    for r in rows:
        parent_group = r[parent_field]
        if parent_group == "unassigned":
            continue
        if not r["best_parent_contig"]:
            continue
        rr = dict(r)
        rr["parent_group"] = parent_group
        filtered.append(rr)
    filtered.sort(key=lambda r: (r["sample_contig"], r["sample_gene_order"]))

    blocks = []
    cur = []
    for row in filtered:
        if not cur:
            cur = [row]
            continue
        prev = cur[-1]
        same = (
            row["sample_contig"] == prev["sample_contig"]
            and row["parent_group"] == prev["parent_group"]
            and row["sample_gene_order"] - prev["sample_gene_order"] <= max_gap
        )
        if require_same_parent_scaffold:
            same = same and row["best_parent_contig"] == prev["best_parent_contig"]
        if same:
            cur.append(row)
        else:
            if len(cur) >= min_genes:
                finalize_block(blocks, sample, block_class, cur)
            cur = [row]
    if cur and len(cur) >= min_genes:
        finalize_block(blocks, sample, block_class, cur)
    return blocks


def write_tsv(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "sample", "block_id", "block_class", "sample_scaffold", "sample_start", "sample_end",
                "parent_group", "parent_scaffold", "parent_start", "parent_end",
                "n_genes", "support_score", "parent_direction"
            ],
            delimiter="\t",
        )
        w.writeheader()
        for r in rows:
            w.writerow(r)


def update_summary(sample: str, strict_rows, display_rows):
    path = OUT_DIR / "block_summary.tsv"
    existing = []
    if path.exists():
        with path.open() as f:
            existing = [r for r in csv.DictReader(f, delimiter="\t") if r["sample"] != sample]
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["sample", "metric", "value"], delimiter="\t")
        w.writeheader()
        for r in existing:
            w.writerow(r)
        for metric, value in [
            ("strict_block_count", len(strict_rows)),
            ("display_block_count", len(display_rows)),
            ("strict_spin_blocks", sum(1 for r in strict_rows if r["parent_group"] == "spin-like")),
            ("strict_quad_blocks", sum(1 for r in strict_rows if r["parent_group"] == "quad-like")),
            ("display_spin_blocks", sum(1 for r in display_rows if r["parent_group"] == "spin-like")),
            ("display_quad_blocks", sum(1 for r in display_rows if r["parent_group"] == "quad-like")),
        ]:
            w.writerow({"sample": sample, "metric": metric, "value": value})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True, choices=["C43", "C48"])
    args = ap.parse_args()

    rows = load_rows(ORTH_DIR / f"{args.sample}.parent_assignment_heavy.tsv")
    strict_rows = derive(rows, args.sample, "strict_parent", "strict", min_genes=8, max_gap=1, require_same_parent_scaffold=True)
    display_rows = derive(rows, args.sample, "display_parent", "display", min_genes=2, max_gap=3, require_same_parent_scaffold=False)

    write_tsv(OUT_DIR / f"{args.sample}.strict_blocks.tsv", strict_rows)
    write_tsv(OUT_DIR / f"{args.sample}.display_blocks.tsv", display_rows)
    update_summary(args.sample, strict_rows, display_rows)


if __name__ == "__main__":
    main()
