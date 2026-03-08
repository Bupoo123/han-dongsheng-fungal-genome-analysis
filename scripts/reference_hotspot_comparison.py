#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import subprocess
import shutil
from pathlib import Path

from analyze_c43_c48_targets import (
    align_pair,
    choose_hits,
    classify_promoter_repeat,
    extract_promoter,
    parse_miniprot,
    read_fasta,
    residue_at_reference_pos,
)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compare FKS1/CYP51A hotspots across samples and reference genomes")
    p.add_argument("--fks1-ref-protein", required=True)
    p.add_argument("--cyp51a-ref-protein", required=True)
    p.add_argument("--genomes", nargs="+", required=True, help="label=genome.fa")
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def run_miniprot(protein: str, genome: str, out_path: Path) -> None:
    miniprot_bin = shutil.which("miniprot") or str(Path.home() / ".local/bin/miniprot")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        subprocess.run(
            [miniprot_bin, "--gff", "--aln", "--trans", "--outs", "0.6", "--outn", "10", genome, protein],
            check=True,
            stdout=fh,
        )


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main() -> int:
    args = parse_args()
    outdir = Path(args.outdir)
    miniprot_dir = outdir / "miniprot"
    miniprot_dir.mkdir(parents=True, exist_ok=True)
    fks1_ref = next(iter(read_fasta(Path(args.fks1_ref_protein)).values())).rstrip("*")
    cyp51a_ref = next(iter(read_fasta(Path(args.cyp51a_ref_protein)).values())).rstrip("*")

    hotspot_rows: list[dict[str, object]] = []
    detail_rows: list[dict[str, object]] = []
    for item in args.genomes:
        label, genome_path = item.split("=", 1)
        genome = read_fasta(Path(genome_path))
        fks1_out = miniprot_dir / f"{label}_fks1.txt"
        cyp_out = miniprot_dir / f"{label}_cyp51a.txt"
        run_miniprot(args.fks1_ref_protein, genome_path, fks1_out)
        run_miniprot(args.cyp51a_ref_protein, genome_path, cyp_out)

        fks_hits = choose_hits(parse_miniprot(fks1_out, label, "FKS1"))
        cyp_hits = choose_hits(parse_miniprot(cyp_out, label, "CYP51A"))

        # Aggregate “reported hotspot detected?”
        fks1_f675 = set()
        fks1_e671 = set()
        fks1_s678 = set()
        for hit in fks_hits:
            aln_ref, aln_sample = align_pair(fks1_ref, hit.protein.rstrip("*"))
            fks1_f675.add(residue_at_reference_pos(aln_ref, aln_sample, 675))
            fks1_e671.add(residue_at_reference_pos(aln_ref, aln_sample, 671))
            fks1_s678.add(residue_at_reference_pos(aln_ref, aln_sample, 678))

        cyp_g54 = set()
        cyp_l98 = set()
        cyp_y121 = set()
        cyp_m220 = set()
        cyp_t289 = set()
        cyp_g448 = set()
        promoter_statuses = []
        for hit in cyp_hits:
            aln_ref, aln_sample = align_pair(cyp51a_ref, hit.protein.rstrip("*"))
            cyp_g54.add(residue_at_reference_pos(aln_ref, aln_sample, 54))
            cyp_l98.add(residue_at_reference_pos(aln_ref, aln_sample, 98))
            cyp_y121.add(residue_at_reference_pos(aln_ref, aln_sample, 121))
            cyp_m220.add(residue_at_reference_pos(aln_ref, aln_sample, 220))
            cyp_t289.add(residue_at_reference_pos(aln_ref, aln_sample, 289))
            cyp_g448.add(residue_at_reference_pos(aln_ref, aln_sample, 448))
            promoter_seq, status = extract_promoter(genome, hit, flank=1500)
            promoter_class, _ = classify_promoter_repeat(promoter_seq) if promoter_seq else ("上游区域装配不足，无法判断", "")
            if status == "partial":
                promoter_class = "上游区域装配不足，无法判断"
            promoter_statuses.append(promoter_class)
            detail_rows.append(
                {
                    "label": label,
                    "gene": "CYP51A",
                    "hit_name": hit.label,
                    "contig": hit.contig,
                    "strand": hit.strand,
                    "G54": "".join(sorted(cyp_g54)),
                    "L98": "".join(sorted(cyp_l98)),
                    "Y121": "".join(sorted(cyp_y121)),
                    "M220": "".join(sorted(cyp_m220)),
                    "T289": "".join(sorted(cyp_t289)),
                    "G448": "".join(sorted(cyp_g448)),
                    "promoter_status": promoter_class,
                }
            )

        hotspot_rows.append(
            {
                "label": label,
                "FKS1_hit_count": len(fks_hits),
                "FKS1_E671": ",".join(sorted(fks1_e671)),
                "FKS1_S678": ",".join(sorted(fks1_s678)),
                "FKS1_F675S_reported_hotspot_detected": "yes" if "S" in fks1_f675 else "no",
                "FKS1_other_F675_change": ",".join(sorted(a for a in fks1_f675 if a not in {"F", "S"})),
                "CYP51A_hit_count": len(cyp_hits),
                "CYP51A_G54_reported_hotspot_detected": "yes" if any(a != "G" for a in cyp_g54 if a != "NA") else "no",
                "CYP51A_L98H_detected": "yes" if "H" in cyp_l98 else "no",
                "CYP51A_Y121F_detected": "yes" if "F" in cyp_y121 else "no",
                "CYP51A_M220_change": ",".join(sorted(cyp_m220)),
                "CYP51A_M220_reported_hotspot_detected": "yes" if any(a != "M" for a in cyp_m220 if a != "NA") else "no",
                "CYP51A_T289A_detected": "yes" if "A" in cyp_t289 else "no",
                "CYP51A_G448S_detected": "yes" if "S" in cyp_g448 else "no",
                "CYP51A_TR34_detected": "yes" if any(x == "发现 TR34/TR46 类似重复" for x in promoter_statuses) else "no",
                "CYP51A_TR46_detected": "yes" if any(x == "发现 TR34/TR46 类似重复" for x in promoter_statuses) else "no",
                "CYP51A_promoter_repeat_summary": "; ".join(promoter_statuses),
            }
        )
    write_tsv(
        outdir / "hotspot_detection_summary.tsv",
        hotspot_rows,
        [
            "label",
            "FKS1_hit_count",
            "FKS1_E671",
            "FKS1_S678",
            "FKS1_F675S_reported_hotspot_detected",
            "FKS1_other_F675_change",
            "CYP51A_hit_count",
            "CYP51A_G54_reported_hotspot_detected",
            "CYP51A_L98H_detected",
            "CYP51A_Y121F_detected",
            "CYP51A_M220_change",
            "CYP51A_M220_reported_hotspot_detected",
            "CYP51A_T289A_detected",
            "CYP51A_G448S_detected",
            "CYP51A_TR34_detected",
            "CYP51A_TR46_detected",
            "CYP51A_promoter_repeat_summary",
        ],
    )
    write_tsv(
        outdir / "hotspot_detection_detail.tsv",
        detail_rows,
        ["label", "gene", "hit_name", "contig", "strand", "G54", "L98", "Y121", "M220", "T289", "G448", "promoter_status"],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
