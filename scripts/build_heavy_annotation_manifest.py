#!/usr/bin/env python3
from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")
OUT_DIR = ROOT / "output/analysis/c43_c48/09_heavy_macrosynteny/annotations"

SOURCES = {
    "C43": ROOT / "output/analysis/c43_c48/08_synteny_parental/annotations/C43.meta.tsv",
    "C48": ROOT / "output/analysis/c43_c48/08_synteny_parental/annotations/C48.meta.tsv",
    "SPI": ROOT / "output/analysis/c43_c48/08_synteny_parental/parent_refs/SPI.meta.tsv",
    "QUA": ROOT / "output/analysis/c43_c48/08_synteny_parental/parent_refs/QUA.meta.tsv",
}

FIELDS = ["genome", "protein_id", "gene_id", "seqid", "start", "end", "strand", "gene_order"]


def read_rows(path: Path, genome: str):
    with path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            yield {
                "genome": genome,
                "protein_id": row["protein_id"],
                "gene_id": row["gene_id"],
                "seqid": row["seqid"],
                "start": int(row["start"]),
                "end": int(row["end"]),
                "strand": row["strand"],
                "gene_order": int(row["gene_order"]),
            }


def write_rows(path: Path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        for row in rows:
            w.writerow(row)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest_rows = []
    per_genome = {}

    for genome, src in SOURCES.items():
        rows = sorted(read_rows(src, genome), key=lambda r: (r["seqid"], r["gene_order"]))
        per_genome[genome] = rows
        manifest_rows.extend(rows)
        write_rows(OUT_DIR / f"{genome}.annotation.tsv", rows)

    write_rows(OUT_DIR / "annotation_manifest.tsv", sorted(manifest_rows, key=lambda r: (r["genome"], r["seqid"], r["gene_order"])))


if __name__ == "__main__":
    main()
