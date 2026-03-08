#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def load_blast(path: Path):
    with path.open() as f:
        reader = csv.reader(f, delimiter="\t")
        rows = []
        for r in reader:
            if not r:
                continue
            rows.append(
                {
                    "qseqid": r[0],
                    "sseqid": r[1],
                    "pident": r[2],
                    "length": r[3],
                    "qlen": r[4],
                    "slen": r[5],
                    "evalue": r[6],
                    "bitscore": r[7],
                    "qcovs": r[8],
                }
            )
        return rows


def load_meta(path: Path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def best_hits(rows):
    best = {}
    for r in rows:
        q = r["qseqid"]
        current = best.get(q)
        score = (float(r["bitscore"]), float(r["pident"]), float(r["qcovs"]))
        if current is None:
            best[q] = r
        else:
            cscore = (float(current["bitscore"]), float(current["pident"]), float(current["qcovs"]))
            if score > cscore:
                best[q] = r
    return best


def parent_from_id(protein_id: str):
    if protein_id.startswith("SPI__"):
        return "spin-like"
    if protein_id.startswith("QUA__"):
        return "quad-like"
    return "unknown"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample-meta", required=True)
    ap.add_argument("--parent-meta", required=True)
    ap.add_argument("--forward", required=True)
    ap.add_argument("--reverse", required=True)
    ap.add_argument("--out-rbbh", required=True)
    ap.add_argument("--out-assign", required=True)
    args = ap.parse_args()

    sample_meta = {r["protein_id"]: r for r in load_meta(Path(args.sample_meta))}
    parent_meta = {r["protein_id"]: r for r in load_meta(Path(args.parent_meta))}
    fwd_best = best_hits(load_blast(Path(args.forward)))
    rev_best = best_hits(load_blast(Path(args.reverse)))

    out_rbbh = Path(args.out_rbbh)
    out_assign = Path(args.out_assign)
    out_rbbh.parent.mkdir(parents=True, exist_ok=True)

    kept = []
    with out_rbbh.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "sample_protein", "sample_gene", "sample_contig", "sample_gene_order",
                "sample_start", "sample_end",
                "best_parent_gene", "best_parent_species", "best_parent_contig", "best_parent_gene_order",
                "best_parent_start", "best_parent_end", "rbh_pass", "bitscore", "pident", "coverage"
            ],
            delimiter="\t",
        )
        w.writeheader()
        for protein_id, meta in sorted(sample_meta.items(), key=lambda kv: (kv[1]["seqid"], int(kv[1]["gene_order"]))):
            hit = fwd_best.get(protein_id)
            if hit is None:
                row = {
                    "sample_protein": protein_id,
                    "sample_gene": meta["gene_id"],
                    "sample_contig": meta["seqid"],
                    "sample_gene_order": meta["gene_order"],
                    "sample_start": meta["start"],
                    "sample_end": meta["end"],
                    "best_parent_gene": "",
                    "best_parent_species": "unassigned",
                    "best_parent_contig": "",
                    "best_parent_gene_order": "",
                    "best_parent_start": "",
                    "best_parent_end": "",
                    "rbh_pass": "0",
                    "bitscore": "",
                    "pident": "",
                    "coverage": "",
                }
                w.writerow(row)
                continue
            parent_protein = hit["sseqid"]
            reciprocal = rev_best.get(parent_protein)
            rbh = bool(reciprocal and reciprocal["sseqid"] == protein_id)
            parent_species = parent_from_id(parent_protein)
            pmeta = parent_meta.get(parent_protein, {})
            row = {
                "sample_protein": protein_id,
                "sample_gene": meta["gene_id"],
                "sample_contig": meta["seqid"],
                "sample_gene_order": meta["gene_order"],
                "sample_start": meta["start"],
                "sample_end": meta["end"],
                "best_parent_gene": parent_protein,
                "best_parent_species": parent_species,
                "best_parent_contig": pmeta.get("seqid", ""),
                "best_parent_gene_order": pmeta.get("gene_order", ""),
                "best_parent_start": pmeta.get("start", ""),
                "best_parent_end": pmeta.get("end", ""),
                "rbh_pass": "1" if rbh else "0",
                "bitscore": hit["bitscore"],
                "pident": hit["pident"],
                "coverage": hit["qcovs"],
            }
            w.writerow(row)
            kept.append(row)

    with out_assign.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "sample_gene", "sample_contig", "sample_gene_order", "best_parent_gene",
                "sample_start", "sample_end",
                "best_parent_species", "best_parent_contig", "best_parent_gene_order", "best_parent_start",
                "best_parent_end", "rbh_pass", "bitscore", "pident", "coverage", "assigned_parent"
            ],
            delimiter="\t",
        )
        w.writeheader()
        for row in kept:
            assigned = "unassigned"
            if row["rbh_pass"] == "1":
                assigned = row["best_parent_species"]
            out = dict(row)
            out["assigned_parent"] = assigned
            del out["sample_protein"]
            w.writerow(out)


if __name__ == "__main__":
    main()
