#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")
ORTH = ROOT / "output/analysis/c43_c48/09_heavy_macrosynteny/orthology"
BLOCKS = ROOT / "output/analysis/c43_c48/09_heavy_macrosynteny/blocks"


def read_tsv(path: Path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path: Path, fieldnames, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for row in rows:
            w.writerow(row)


def main():
    assignment_audit = []
    for sample in ["C43", "C48"]:
        rows = read_tsv(ORTH / f"{sample}.parent_assignment_heavy.tsv")
        for row in rows:
            assignment_audit.append({
                "sample": sample,
                "sample_gene": row["sample_gene"],
                "sample_contig": row["sample_contig"],
                "sample_gene_order": row["sample_gene_order"],
                "best_parent_species": row["best_parent_species"],
                "strict_parent": row["strict_parent"],
                "display_parent": row["display_parent"],
                "confidence": row["confidence"],
                "confidence_reason": row["confidence_reason"],
                "bitscore": row["bitscore"],
                "coverage": row["coverage"],
                "bitscore_gap": row["bitscore_gap"],
            })

        for cls in ["strict", "display"]:
            blocks = read_tsv(BLOCKS / f"{sample}.{cls}_blocks.tsv")
            rows_out = []
            for block in blocks:
                support = float(block["support_score"])
                rows_out.append({
                    "sample": sample,
                    "block_id": block["block_id"],
                    "block_class": cls,
                    "sample_scaffold": block["sample_scaffold"],
                    "sample_start": block["sample_start"],
                    "sample_end": block["sample_end"],
                    "parent_group": block["parent_group"],
                    "parent_scaffold": block["parent_scaffold"],
                    "n_genes": block["n_genes"],
                    "support_score": block["support_score"],
                    "inclusion_reason": "high_confidence_run" if cls == "strict" else ("display_dense_run" if support >= 0.5 else "display_low_support_dense_run"),
                })
            write_tsv(
                BLOCKS / f"{sample}.heavy_block_audit.tsv" if cls == "display" else BLOCKS / f"{sample}.heavy_block_audit_strict.tsv",
                ["sample", "block_id", "block_class", "sample_scaffold", "sample_start", "sample_end", "parent_group", "parent_scaffold", "n_genes", "support_score", "inclusion_reason"],
                rows_out,
            )

    write_tsv(
        ORTH / "heavy_assignment_audit.tsv",
        ["sample", "sample_gene", "sample_contig", "sample_gene_order", "best_parent_species", "strict_parent", "display_parent", "confidence", "confidence_reason", "bitscore", "coverage", "bitscore_gap"],
        assignment_audit,
    )


if __name__ == "__main__":
    main()
