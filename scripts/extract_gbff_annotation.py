#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation


def load_handle(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("r")


def strand_symbol(value: int | None) -> str:
    if value == 1:
        return "+"
    if value == -1:
        return "-"
    return "."


def iter_parts(location):
    if isinstance(location, CompoundLocation):
        return list(location.parts)
    return [location]


def write_gff_feature(out, seqid: str, source: str, ftype: str, start: int, end: int, score: str, strand: str, phase: str, attrs: dict[str, str]):
    attr_str = ";".join(f"{k}={v}" for k, v in attrs.items())
    out.write(f"{seqid}\t{source}\t{ftype}\t{start}\t{end}\t{score}\t{strand}\t{phase}\t{attr_str}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--out-gff", required=True)
    ap.add_argument("--out-faa", required=True)
    ap.add_argument("--prefix", required=True)
    args = ap.parse_args()

    in_path = Path(args.input)
    out_gff = Path(args.out_gff)
    out_faa = Path(args.out_faa)
    out_gff.parent.mkdir(parents=True, exist_ok=True)
    out_faa.parent.mkdir(parents=True, exist_ok=True)

    gene_counter = 0
    mrna_counter = 0
    protein_counter = 0

    with load_handle(in_path) as handle, out_gff.open("w") as gffh, out_faa.open("w") as faah:
        gffh.write("##gff-version 3\n")
        for record in SeqIO.parse(handle, "genbank"):
            gffh.write(f"##sequence-region {record.id} 1 {len(record.seq)}\n")
            for feat in record.features:
                if feat.type != "CDS":
                    continue
                gene_counter += 1
                mrna_counter += 1
                protein_counter += 1
                protein_id = feat.qualifiers.get("protein_id", [f"{args.prefix}_prot{protein_counter:05d}"])[0]
                locus_tag = feat.qualifiers.get("locus_tag", [protein_id])[0]
                product = feat.qualifiers.get("product", ["hypothetical protein"])[0].replace(";", ",")
                gene_id = f"{args.prefix}_gene{gene_counter:05d}"
                mrna_id = f"{args.prefix}_mrna{mrna_counter:05d}"
                seqid = record.id
                strand = strand_symbol(feat.location.strand)
                start = int(feat.location.start) + 1
                end = int(feat.location.end)
                write_gff_feature(
                    gffh, seqid, "GenBank", "gene", start, end, ".", strand, ".",
                    {"ID": gene_id, "Name": locus_tag, "product": product}
                )
                write_gff_feature(
                    gffh, seqid, "GenBank", "mRNA", start, end, ".", strand, ".",
                    {"ID": mrna_id, "Parent": gene_id, "Name": protein_id, "product": product}
                )
                parts = iter_parts(feat.location)
                for idx, part in enumerate(parts, start=1):
                    pstart = int(part.start) + 1
                    pend = int(part.end)
                    write_gff_feature(
                        gffh, seqid, "GenBank", "CDS", pstart, pend, ".", strand, "0",
                        {"ID": f"{mrna_id}.cds{idx}", "Parent": mrna_id, "protein_id": protein_id, "product": product}
                    )
                translation = feat.qualifiers.get("translation", [])
                if translation:
                    seq = translation[0]
                else:
                    cds_seq: Seq = feat.extract(record.seq)
                    codon_start = int(feat.qualifiers.get("codon_start", ["1"])[0])
                    transl_table = int(feat.qualifiers.get("transl_table", ["1"])[0])
                    seq = str(cds_seq[codon_start - 1 :].translate(table=transl_table, to_stop=True))
                if seq:
                    faah.write(f">{protein_id} gene={gene_id} locus_tag={locus_tag} product={product}\n")
                    for i in range(0, len(seq), 80):
                        faah.write(seq[i:i + 80] + "\n")


if __name__ == "__main__":
    main()
