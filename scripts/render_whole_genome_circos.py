#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")
TRACK_DIR = ROOT / "output/analysis/whole_genome_circos/tracks"
OUT_DIR = ROOT / "output/analysis/whole_genome_circos/figures"
SUMMARY_PATH = ROOT / "output/analysis/whole_genome_circos/logs/render_summary.tsv"

CONTIG_COLORS = [
    "#a87400",
    "#7a8600",
    "#a08e00",
    "#d10000",
    "#ff1e1e",
    "#ff00c8",
    "#f2c9ce",
    "#ff9d00",
    "#6f8fb3",
    "#5b7c6a",
]


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser()
    ap.add_argument("--track-dir", default=str(TRACK_DIR))
    ap.add_argument("--outdir", default=str(OUT_DIR))
    ap.add_argument("--summary-path", default=str(SUMMARY_PATH))
    ap.add_argument("--sample", action="append", dest="samples")
    return ap.parse_args()


def read_track_rows(path: Path) -> list[dict[str, str]]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def angle_to_text_rotation(theta: float) -> tuple[float, str]:
    angle_deg = math.degrees(theta)
    if 90 < angle_deg < 270:
        return angle_deg + 180, "right"
    return angle_deg, "left"


def render_sample(sample: str, track_path: Path, out_path: Path) -> dict[str, str]:
    rows = read_track_rows(track_path)
    if not rows:
        raise ValueError(f"No track rows in {track_path}")

    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    contig_lengths: dict[str, int] = {}
    for row in rows:
        grouped[row["seqid"]].append(row)
        contig_lengths[row["seqid"]] = int(row["contig_length"])

    ordered = sorted(grouped, key=lambda seqid: int(grouped[seqid][0]["contig_rank"]))
    total_bp = sum(contig_lengths[seqid] for seqid in ordered)
    gap = math.radians(2.3)
    usable = 2 * math.pi - gap * len(ordered)

    starts: dict[str, float] = {}
    cur = math.pi / 2
    for seqid in ordered:
        span = usable * contig_lengths[seqid] / total_bp
        starts[seqid] = cur
        cur += span + gap

    max_gene = max(int(row["gene_density"]) for row in rows) or 1

    fig = plt.figure(figsize=(10, 10), facecolor="#f2f2f2")
    ax = plt.subplot(111, projection="polar")
    ax.set_facecolor("#f2f2f2")
    ax.set_theta_direction(-1)
    ax.set_theta_offset(math.pi / 2)
    ax.set_ylim(0, 1.08)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)

    for idx, seqid in enumerate(ordered):
        contig_rows = grouped[seqid]
        contig_len = contig_lengths[seqid]
        contig_start = starts[seqid]
        contig_span = usable * contig_len / total_bp
        contig_color = CONTIG_COLORS[idx % len(CONTIG_COLORS)]

        ax.bar(
            x=contig_start + contig_span / 2,
            height=0.075,
            width=contig_span,
            bottom=0.955,
            color=contig_color,
            edgecolor="white",
            linewidth=1.2,
            align="center",
        )

        theta_points = []
        gc_points = []
        for row in contig_rows:
            start_bp = int(row["start"]) - 1
            end_bp = int(row["end"])
            theta_start = contig_start + contig_span * (start_bp / contig_len)
            theta_end = contig_start + contig_span * (end_bp / contig_len)
            theta_mid = (theta_start + theta_end) / 2
            theta_width = max(theta_end - theta_start, 1e-4)
            gene_height = 0.2 * (int(row["gene_density"]) / max_gene)

            ax.bar(
                x=theta_mid,
                height=gene_height,
                width=theta_width,
                bottom=0.68,
                color="#5bc0eb",
                edgecolor="#5bc0eb",
                linewidth=0,
                align="center",
            )

            theta_points.append(theta_mid)
            gc_points.append(0.38 + 0.18 * float(row["gc_fraction"]))

        ax.plot(theta_points, gc_points, color="#74c476", linewidth=1.1)

        mid = contig_start + contig_span / 2
        rotation, ha = angle_to_text_rotation(mid)
        ax.text(
            mid,
            1.06,
            f"Chr{idx + 1}",
            rotation=rotation,
            rotation_mode="anchor",
            ha=ha,
            va="center",
            fontsize=8,
            color="#222222",
        )

    ax.text(0, 0.10, "Gene density", color="#5bc0eb", fontsize=11, ha="center")
    ax.text(0, 0.04, "GC content", color="#74c476", fontsize=11, ha="center")
    ax.set_title(sample, y=1.08, fontsize=18, color="#222222")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)

    return {
        "sample": sample,
        "retained_contigs": str(len(ordered)),
        "retained_bp": str(total_bp),
        "window_size": rows[0]["window_bp"],
        "contig_threshold": "100000",
        "figure_path": str(out_path),
    }


def write_summary(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "sample",
                "retained_contigs",
                "retained_bp",
                "window_size",
                "contig_threshold",
                "figure_path",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    track_dir = Path(args.track_dir)
    outdir = Path(args.outdir)
    wanted = set(args.samples or [])

    summary_rows = []
    for track_path in sorted(track_dir.glob("*.windows.tsv")):
        sample = track_path.name.replace(".windows.tsv", "")
        if wanted and sample not in wanted:
            continue
        out_path = outdir / f"{sample}_whole_genome_circos.png"
        summary_rows.append(render_sample(sample, track_path, out_path))
        print(f"{sample}\t{out_path}")

    if summary_rows:
        write_summary(Path(args.summary_path), summary_rows)


if __name__ == "__main__":
    main()
