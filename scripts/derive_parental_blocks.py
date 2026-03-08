#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def load_fai(path: Path):
    data = {}
    with path.open() as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            data[cols[0]] = int(cols[1])
    return data


def direction_ok(prev_order: int, curr_order: int, direction: int | None):
    diff = curr_order - prev_order
    if diff == 0:
        return False
    if direction is None:
        return True
    return diff * direction > 0


def finalize_block(block, blocks, scaffold_lengths):
    if not block["genes"]:
        return
    rows = block["genes"]
    blocks.append(
        {
            "sample": block["sample"],
            "sample_scaffold": block["sample_scaffold"],
            "sample_scaffold_length": scaffold_lengths.get(block["sample_scaffold"], 0),
            "block_id": f"{block['sample']}_block_{len(blocks)+1:04d}",
            "assigned_parent": block["assigned_parent"],
            "parent_scaffold": block["parent_scaffold"],
            "parent_direction": "+" if (block["direction"] or 1) > 0 else "-",
            "n_genes": len(rows),
            "start_gene": rows[0]["sample_gene"],
            "end_gene": rows[-1]["sample_gene"],
            "start_pos": rows[0]["sample_start"],
            "end_pos": rows[-1]["sample_end"],
            "parent_start": rows[0]["parent_start"],
            "parent_end": rows[-1]["parent_end"],
        }
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--out-blocks", required=True)
    ap.add_argument("--out-scaffolds", required=True)
    ap.add_argument("--min-genes", type=int, default=15)
    ap.add_argument("--min-scaffold", type=int, default=100000)
    args = ap.parse_args()

    scaffold_lengths = load_fai(Path(args.fai))
    rows = []
    with open(args.input) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["assigned_parent"] == "unassigned":
                continue
            row = {
                "sample_gene": r["sample_gene"],
                "sample_scaffold": r["sample_contig"],
                "sample_order": int(r["sample_gene_order"]),
                "sample_start": int(r["sample_start"]) if r.get("sample_start") else 0,
                "sample_end": int(r["sample_end"]) if r.get("sample_end") else 0,
                "parent": r["assigned_parent"],
                "parent_scaffold": r["best_parent_contig"],
                "parent_order": int(r["best_parent_gene_order"]) if r["best_parent_gene_order"] else 0,
                "parent_start": int(r["best_parent_start"]) if r["best_parent_start"] else 0,
                "parent_end": int(r["best_parent_end"]) if r["best_parent_end"] else 0,
            }
            rows.append(row)

    rows.sort(key=lambda r: (r["sample_scaffold"], r["sample_order"]))

    blocks = []
    current = None
    for row in rows:
        if current is None:
            current = {
                "sample": args.sample,
                "sample_scaffold": row["sample_scaffold"],
                "assigned_parent": row["parent"],
                "parent_scaffold": row["parent_scaffold"],
                "direction": None,
                "genes": [row],
            }
            continue

        prev = current["genes"][-1]
        same_group = (
            row["sample_scaffold"] == current["sample_scaffold"]
            and row["parent"] == current["assigned_parent"]
            and row["parent_scaffold"] == current["parent_scaffold"]
            and row["sample_order"] == prev["sample_order"] + 1
        )

        if same_group and current["direction"] is None and prev["parent_order"] and row["parent_order"]:
            diff = row["parent_order"] - prev["parent_order"]
            current["direction"] = 1 if diff > 0 else -1 if diff < 0 else None

        if same_group and prev["parent_order"] and row["parent_order"]:
            same_group = direction_ok(prev["parent_order"], row["parent_order"], current["direction"])

        if same_group:
            current["genes"].append(row)
        else:
            finalize_block(current, blocks, scaffold_lengths)
            current = {
                "sample": args.sample,
                "sample_scaffold": row["sample_scaffold"],
                "assigned_parent": row["parent"],
                "parent_scaffold": row["parent_scaffold"],
                "direction": None,
                "genes": [row],
            }

    if current is not None:
        finalize_block(current, blocks, scaffold_lengths)

    block_path = Path(args.out_blocks)
    scaff_path = Path(args.out_scaffolds)
    block_path.parent.mkdir(parents=True, exist_ok=True)

    kept = [b for b in blocks if b["n_genes"] >= args.min_genes and b["sample_scaffold_length"] >= args.min_scaffold]
    with block_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "sample", "sample_scaffold", "sample_scaffold_length", "block_id", "assigned_parent",
                "parent_scaffold", "parent_direction", "n_genes", "start_gene", "end_gene",
                "start_pos", "end_pos", "parent_start", "parent_end"
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(kept)

    scaffold_rows = {}
    for name, length in scaffold_lengths.items():
        if length >= args.min_scaffold:
            scaffold_rows[name] = {"sample": args.sample, "sample_scaffold": name, "sample_scaffold_length": length}
    with scaff_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["sample", "sample_scaffold", "sample_scaffold_length"], delimiter="\t")
        w.writeheader()
        for row in sorted(scaffold_rows.values(), key=lambda x: (-x["sample_scaffold_length"], x["sample_scaffold"])):
            w.writerow(row)


if __name__ == "__main__":
    main()
