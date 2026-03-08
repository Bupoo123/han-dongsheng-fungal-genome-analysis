#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import shutil
import sys
import urllib.request
from pathlib import Path
import socket


ASSEMBLY_SUMMARY_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/genomes/genbank/fungi/assembly_summary.txt",
    "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/fungi/assembly_summary.txt",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Fetch NCBI fungal assemblies by assembly accession."
    )
    p.add_argument("--accessions", required=True, help="Text file with one accession per line")
    p.add_argument("--outdir", required=True, help="Directory for downloaded FASTA files")
    p.add_argument(
        "--metadata-out",
        required=True,
        help="TSV path for accession-to-file metadata",
    )
    return p.parse_args()


def read_accessions(path: Path) -> list[str]:
    items: list[str] = []
    for line in path.read_text().splitlines():
        value = line.strip()
        if not value or value.startswith("#"):
            continue
        items.append(value.split()[0])
    return items


def load_assembly_map() -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    for url in ASSEMBLY_SUMMARY_URLS:
        with urllib.request.urlopen(url) as resp:
            for raw in resp:
                line = raw.decode("utf-8", "replace")
                if line.startswith("#assembly_accession") or line.startswith("# assembly_accession"):
                    header = line.rstrip("\n").lstrip("# ").split("\t")
                    break
            else:
                raise RuntimeError(f"Header not found in {url}")
            reader = csv.DictReader(
                (raw.decode("utf-8", "replace") for raw in resp),
                fieldnames=header,
                delimiter="\t",
            )
            for row in reader:
                acc = row["assembly_accession"]
                if acc and acc not in rows:
                    rows[acc] = row
    return rows


def gunzip_to_path(src: Path, dest: Path) -> None:
    with gzip.open(src, "rb") as fin, open(dest, "wb") as fout:
        shutil.copyfileobj(fin, fout)


def main() -> int:
    args = parse_args()
    accessions = read_accessions(Path(args.accessions))
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    metadata_out = Path(args.metadata_out)
    metadata_out.parent.mkdir(parents=True, exist_ok=True)

    summary = load_assembly_map()
    missing: list[str] = []
    with open(metadata_out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(
            [
                "assembly_accession",
                "organism_name",
                "assembly_level",
                "ftp_path",
                "fasta_path",
                "gff_path",
                "protein_faa_path",
            ]
        )
        total = len(accessions)
        for idx, acc in enumerate(accessions, start=1):
            print(f"[{idx}/{total}] {acc}", flush=True)
            row = summary.get(acc)
            if row is None:
                missing.append(acc)
                continue
            ftp_path = row["ftp_path"]
            if not ftp_path or ftp_path == "na":
                missing.append(acc)
                continue
            base = ftp_path.rsplit("/", 1)[-1]
            remote = f"{ftp_path}/{base}_genomic.fna.gz"
            gz_path = outdir / f"{acc}.fna.gz"
            fa_path = outdir / f"{acc}.fna"
            gff_gz = outdir / f"{acc}.gff.gz"
            gff_path = outdir / f"{acc}.gff"
            faa_gz = outdir / f"{acc}.protein.faa.gz"
            faa_path = outdir / f"{acc}.protein.faa"
            if fa_path.exists() and fa_path.stat().st_size > 0:
                print(f"  genome exists: {fa_path}", flush=True)
            else:
                print(f"  downloading genome: {remote}", flush=True)
                urllib.request.urlretrieve(remote, gz_path)
                gunzip_to_path(gz_path, fa_path)
                gz_path.unlink()
            gff_remote = f"{ftp_path}/{base}_genomic.gff.gz"
            faa_remote = f"{ftp_path}/{base}_protein.faa.gz"
            try:
                if not gff_path.exists():
                    urllib.request.urlretrieve(gff_remote, gff_gz)
                    gunzip_to_path(gff_gz, gff_path)
                    gff_gz.unlink()
            except Exception:
                gff_path = Path("")
            try:
                if not faa_path.exists():
                    urllib.request.urlretrieve(faa_remote, faa_gz)
                    gunzip_to_path(faa_gz, faa_path)
                    faa_gz.unlink()
            except Exception:
                faa_path = Path("")
            writer.writerow(
                [
                    acc,
                    row["organism_name"],
                    row["assembly_level"],
                    ftp_path,
                    fa_path,
                    gff_path,
                    faa_path,
                ]
            )

    if missing:
        print("Missing accessions:", ", ".join(missing), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    socket.setdefaulttimeout(120)
    raise SystemExit(main())
