#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


def parse_attrs(attr_text: str) -> dict[str, str]:
    attrs = {}
    for item in attr_text.strip().split(";"):
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        attrs[key] = value
    return attrs


def format_attrs(attrs: dict[str, str]) -> str:
    return ";".join(f"{k}={v}" for k, v in attrs.items())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", required=True)
    ap.add_argument("--faa", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--out-gff", required=True)
    ap.add_argument("--out-faa", required=True)
    ap.add_argument("--out-meta", required=True)
    args = ap.parse_args()

    gff_path = Path(args.gff)
    faa_path = Path(args.faa)
    out_gff = Path(args.out_gff)
    out_faa = Path(args.out_faa)
    out_meta = Path(args.out_meta)
    out_gff.parent.mkdir(parents=True, exist_ok=True)
    out_faa.parent.mkdir(parents=True, exist_ok=True)
    out_meta.parent.mkdir(parents=True, exist_ok=True)

    gene_order = defaultdict(int)
    transcript_rows = {}

    with gff_path.open() as inf, out_gff.open("w") as outf:
        for line in inf:
            if line.startswith("#") or not line.strip():
                outf.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                outf.write(line)
                continue
            seqid, source, ftype, start, end, score, strand, phase, attrs_txt = cols
            attrs = parse_attrs(attrs_txt)

            if "ID" in attrs:
                attrs["ID"] = f"{args.prefix}__{attrs['ID']}"
            if "Parent" in attrs:
                attrs["Parent"] = f"{args.prefix}__{attrs['Parent']}"

            if ftype == "gene":
                gene_order[seqid] += 1
                gene_id = attrs.get("ID")
                transcript_rows[gene_id] = {
                    "gene_id": gene_id,
                    "seqid": seqid,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                    "gene_order": gene_order[seqid],
                }
            elif ftype == "transcript":
                tx_id = attrs.get("ID")
                parent = attrs.get("Parent")
                if parent and parent in transcript_rows:
                    transcript_rows[parent]["transcript_id"] = tx_id
            elif ftype == "CDS":
                parent = attrs.get("Parent")
                gene_id = parent.replace(".t1", "") if parent else None
                # Augutus protein ids align to transcript ids; use transcript-level IDs.
                if gene_id and gene_id in transcript_rows:
                    transcript_rows[gene_id]["transcript_id"] = parent

            cols[8] = format_attrs(attrs)
            outf.write("\t".join(map(str, cols)) + "\n")

    wanted = set()
    with faa_path.open() as inf, out_faa.open("w") as outf:
        for line in inf:
            if line.startswith(">"):
                raw_id = line[1:].strip().split()[0]
                new_id = f"{args.prefix}__{raw_id}"
                wanted.add(new_id)
                outf.write(f">{new_id}\n")
            else:
                outf.write(line)

    with out_meta.open("w", newline="") as outf:
        w = csv.DictWriter(
            outf,
            fieldnames=["protein_id", "gene_id", "seqid", "start", "end", "strand", "gene_order"],
            delimiter="\t",
        )
        w.writeheader()
        for gene_id, row in sorted(transcript_rows.items(), key=lambda kv: (kv[1]["seqid"], kv[1]["gene_order"])):
            tx_id = row.get("transcript_id", gene_id.replace("__g", "__g") + ".t1")
            if tx_id not in wanted:
                fallback = re.sub(r"(__g\d+)$", r"\1.t1", gene_id)
                tx_id = fallback
            if tx_id not in wanted:
                continue
            w.writerow(
                {
                    "protein_id": tx_id,
                    "gene_id": gene_id,
                    "seqid": row["seqid"],
                    "start": row["start"],
                    "end": row["end"],
                    "strand": row["strand"],
                    "gene_order": row["gene_order"],
                }
            )


if __name__ == "__main__":
    main()
