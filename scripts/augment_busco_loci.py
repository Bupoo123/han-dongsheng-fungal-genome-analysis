#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

import pandas as pd

from analyze_c43_c48_targets import choose_hits, parse_miniprot, read_fasta


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Augment selected BUSCO loci with targeted extra reference genomes")
    p.add_argument("--manifest", required=True)
    p.add_argument("--supplement-genomes", nargs="+", required=True, help="label=genome.fa")
    p.add_argument("--outdir", required=True)
    p.add_argument("--cpu", type=int, default=4)
    return p.parse_args()


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def overlap(a: tuple[str, int, int], b: tuple[str, int, int]) -> bool:
    if a[0] != b[0]:
        return False
    return not (a[2] < b[1] or b[2] < a[1])


def pick_queries(records: dict[str, str]) -> list[tuple[str, str]]:
    preferred = [
        ("GCA_013305935.1_copy1", "GCA_013305935.1_copy2"),
        ("C43_copy1", "C43_copy2"),
    ]
    for a, b in preferred:
        if a in records and b in records:
            return [(a, records[a]), (b, records[b])]
    grouped: dict[str, list[str]] = defaultdict(list)
    for label in records:
        base = label.split("_copy")[0]
        grouped[base].append(label)
    for base, labels in grouped.items():
        if len(labels) >= 2:
            labels = sorted(labels)[:2]
            return [(labels[0], records[labels[0]]), (labels[1], records[labels[1]])]
    raise RuntimeError("Could not find two query proteins")


def align_and_tree(locus: str, faa: Path, outdir: Path, cpu: int) -> tuple[Path, Path]:
    mafft_bin = shutil.which("mafft") or "/opt/homebrew/bin/mafft"
    iqtree_bin = shutil.which("iqtree2") or shutil.which("iqtree") or str(Path.home() / ".local/bin/iqtree2")
    locus_dir = outdir / "loci" / locus
    locus_dir.mkdir(parents=True, exist_ok=True)
    aligned = locus_dir / f"{locus}.aligned.fa"
    prefix = locus_dir / locus
    target_faa = locus_dir / f"{locus}.faa"
    if faa.resolve() != target_faa.resolve():
        shutil.copy2(faa, target_faa)
    with open(aligned, "w") as out_fh:
        subprocess.run([mafft_bin, "--quiet", "--thread", "1", str(faa)], check=True, stdout=out_fh)
    subprocess.run(
        [
            iqtree_bin,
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
    return aligned, prefix.with_suffix(".treefile")


def main() -> int:
    args = parse_args()
    manifest = pd.read_csv(args.manifest, sep="\t")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    supplement = dict(item.split("=", 1) for item in args.supplement_genomes)
    rows = []

    for _, row in manifest.iterrows():
        locus = str(row["locus"])
        orig_tree = Path(row["treefile"])
        orig_dir = orig_tree.parent
        orig_faa = orig_dir / f"{locus}.faa"
        orig_map = orig_dir / f"{locus}.label_map.tsv"
        records = read_fasta(orig_faa)
        queries = pick_queries(records)

        locus_dir = outdir / "loci" / locus
        locus_dir.mkdir(parents=True, exist_ok=True)
        aug_faa = locus_dir / f"{locus}.faa"
        aug_map = locus_dir / f"{locus}.label_map.tsv"
        with open(aug_faa, "w") as faa_fh, open(aug_map, "w", newline="") as map_fh:
            writer = csv.writer(map_fh, delimiter="\t")
            writer.writerow(["short_label", "full_label"])
            for short, seq in records.items():
                faa_fh.write(f">{short}\n{seq}\n")
            with open(orig_map) as orig_fh:
                next(orig_fh)
                for line in orig_fh:
                    map_fh.write(line)

            for supp_label, genome in supplement.items():
                used_regions: list[tuple[str, int, int]] = []
                for idx, (query_label, query_seq) in enumerate(queries, start=1):
                    query_fa = locus_dir / f"{supp_label}_query{idx}.fa"
                    miniprot_out = locus_dir / f"{supp_label}_query{idx}.miniprot.txt"
                    query_fa.write_text(f">{query_label}\n{query_seq}\n")
                    with open(miniprot_out, "w") as out_fh:
                        subprocess.run(
                            [
                                shutil.which("miniprot") or str(Path.home() / ".local/bin/miniprot"),
                                "--gff",
                                "--aln",
                                "--trans",
                                "--outs",
                                "0.6",
                                "--outn",
                                "10",
                                genome,
                                str(query_fa),
                            ],
                            check=True,
                            stdout=out_fh,
                        )
                    hits = choose_hits(parse_miniprot(miniprot_out, supp_label, locus), top_n=5)
                    selected = None
                    for hit in hits:
                        region = (hit.contig, min(hit.start, hit.end), max(hit.start, hit.end))
                        if all(not overlap(region, used) for used in used_regions):
                            selected = hit
                            used_regions.append(region)
                            break
                    if selected is None:
                        continue
                    short = f"{supp_label}_copy{idx}"
                    faa_fh.write(f">{short}\n{selected.protein.rstrip('*')}\n")
                    writer.writerow([short, f"{supp_label}|{selected.reference_id}|targeted"])

        aligned, treefile = align_and_tree(locus, aug_faa, outdir, args.cpu)
        rows.append(
            {
                "locus": locus,
                "aligned_fasta": aligned,
                "treefile": treefile,
                "label_map": aug_map,
                "mode": "extended_augmented",
                "final_rank": row["final_rank"],
            }
        )

    write_tsv(outdir / "extended_augmented_manifest.tsv", rows, ["locus", "aligned_fasta", "treefile", "label_map", "mode", "final_rank"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
