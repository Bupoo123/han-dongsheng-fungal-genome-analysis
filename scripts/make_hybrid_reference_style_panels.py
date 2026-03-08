#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, PathPatch, Wedge
from matplotlib.path import Path as MplPath
from PIL import Image

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 13, "axes.labelsize": 11})


COLORS = {
    "hybrid": "#7b1e5a",
    "spin": "#1f8ed6",
    "quad": "#d94a1e",
    "nid": "#7a7a7a",
    "c43": "#c43d4b",
    "c48": "#2f6db3",
    "alatus": "#6b8e23",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build standalone A/C/simplified-B figures inspired by the hybrid reference figure")
    p.add_argument("--analysis-dir", required=True)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def save_all(fig: plt.Figure, outbase: Path, dpi: int = 300) -> None:
    outbase.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outbase.with_suffix(".png"), dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(outbase.with_suffix(".pdf"), dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(outbase.with_suffix(".svg"), dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def trim_whitespace(img: Image.Image, margin: int = 12) -> Image.Image:
    arr = np.asarray(img.convert("RGB"))
    mask = np.any(arr < 245, axis=2)
    ys, xs = np.where(mask)
    if len(xs) == 0 or len(ys) == 0:
        return img
    left = max(int(xs.min()) - margin, 0)
    right = min(int(xs.max()) + margin + 1, img.width)
    top = max(int(ys.min()) - margin, 0)
    bottom = min(int(ys.max()) + margin + 1, img.height)
    return img.crop((left, top, right, bottom))


def parse_busco_summary(path: Path) -> dict[str, float]:
    payload = json.loads(path.read_text())
    one_line = payload["results"]["one_line_summary"]
    # Example: C:99.6%[S:0.9%,D:98.7%],F:0.0%,M:0.4%,n:3546,E:8.3%
    dup_pct = float(one_line.split("D:")[1].split("%")[0])
    n = int(one_line.split("n:")[1].split(",")[0])
    return {"duplicated_pct": dup_pct, "n_buscos": n}


def fasta_size(path: Path) -> int:
    total = 0
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def build_panel_a(analysis_dir: Path, outdir: Path) -> None:
    refset = pd.read_csv(analysis_dir / "05_tables" / "busco_parental_reference_set.tsv", sep="\t")
    candidates = {
        "C43": ("C43", COLORS["hybrid"], "A. latus C43"),
        "C48": ("C48", COLORS["hybrid"], "A. latus C48"),
        "GCA_013305935.1": ("GCA_013305935.1", COLORS["hybrid"], "A. latus MO46149"),
        "GCA_003574815.1": ("GCA_003574815.1", COLORS["spin"], "A. spinulosporus"),
        "GCA_013305525.1": ("GCA_013305525.1", COLORS["quad"], "A. quadrilineatus"),
        "GCA_000011425.1": ("GCA_000011425.1", COLORS["nid"], "A. nidulans"),
    }
    rows = []
    for acc, (_, color, label) in candidates.items():
        rec = refset[refset["assembly_accession"] == acc].iloc[0]
        fasta = Path(str(rec["fasta_path"]))
        if not fasta.is_absolute():
            fasta = Path.cwd() / fasta
        if acc in {"C43", "C48", "GCA_013305935.1", "GCA_000011425.1"}:
            short_json = analysis_dir / "01_busco" / "raw" / acc / "run_eurotiomycetes_odb10" / "short_summary.json"
        else:
            short_json = analysis_dir / "01_busco" / "parental_panelA_raw" / acc / "run_eurotiomycetes_odb10" / "short_summary.json"
        summary = parse_busco_summary(short_json)
        rows.append(
            {
                "assembly": acc,
                "label": label,
                "color": color,
                "assembly_mb": fasta_size(fasta) / 1_000_000,
                "duplicated_pct": summary["duplicated_pct"],
                "duplicated_count_k": (summary["duplicated_pct"] * summary["n_buscos"] / 100.0) / 1000.0,
            }
        )

    fig = plt.figure(figsize=(8.6, 6.6), facecolor="white")
    ax = fig.add_subplot(111, projection="3d")
    label_offsets = {
        "A. latus C43": (0.45, 0.06, 1.8),
        "A. latus C48": (0.45, -0.03, 1.0),
        "A. latus MO46149": (0.45, -0.11, 0.3),
        "A. spinulosporus": (0.55, 0.03, 0.9),
        "A. quadrilineatus": (0.55, 0.07, 1.1),
        "A. nidulans": (0.55, -0.02, 1.0),
    }
    short_labels = {
        "A. latus C43": "C43",
        "A. latus C48": "C48",
        "A. latus MO46149": "MO46149",
        "A. spinulosporus": "spin",
        "A. quadrilineatus": "quad",
        "A. nidulans": "nid",
    }
    for row in rows:
        ax.scatter(row["assembly_mb"], row["duplicated_count_k"], row["duplicated_pct"], s=90, color=row["color"], edgecolor="white", linewidth=1.0)
        dx, dy, dz = label_offsets[row["label"]]
        ax.text(
            row["assembly_mb"] + dx,
            row["duplicated_count_k"] + dy,
            row["duplicated_pct"] + dz,
            short_labels[row["label"]],
            color=row["color"],
            fontsize=9,
            fontweight="bold",
        )

    ax.set_xlabel("Assembly size (Mb)", labelpad=10)
    ax.set_ylabel("Duplicated BUSCO count (x10^3)", labelpad=12)
    ax.set_zlabel("Duplicated BUSCOs (%)", labelpad=8)
    ax.view_init(elev=19, azim=-62)
    ax.set_ylim(0, 4.2)
    ax.set_zlim(0, 105)
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.xaxis.pane.set_facecolor((0.98, 0.98, 0.98, 1))
    ax.yaxis.pane.set_facecolor((0.98, 0.98, 0.98, 1))
    ax.zaxis.pane.set_facecolor((0.98, 0.98, 0.98, 1))
    ax.text2D(0.01, 0.98, "A", transform=ax.transAxes, fontsize=17, fontweight="bold")
    ax.text2D(0.14, 0.94, "Hybrid genome overview", transform=ax.transAxes, fontsize=13, fontweight="bold")
    ax.text2D(0.14, 0.90, "Assembly size, duplicated BUSCO count, and duplicated BUSCO percentage", transform=ax.transAxes, fontsize=9, color="#505050")
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["hybrid"], markersize=8, label="A. latus hybrids"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["spin"], markersize=8, label="A. spinulosporus"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["quad"], markersize=8, label="A. quadrilineatus"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS["nid"], markersize=8, label="A. nidulans"),
    ]
    leg = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 0.82), frameon=False, fontsize=8)
    for txt in leg.get_texts():
        txt.set_color("#333333")
    save_all(fig, outdir / "panel_A_hybrid_overview")


def bezier_patch(p0, p1, c0, c1, color, alpha=0.65, lw=1.0) -> PathPatch:
    path = MplPath([p0, c0, c1, p1], [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
    return PathPatch(path, facecolor="none", edgecolor=color, lw=lw, alpha=alpha, capstyle="round")


def build_panel_b(analysis_dir: Path, outdir: Path) -> None:
    assign = pd.read_csv(analysis_dir / "05_tables" / "busco_parental_assignment.tsv", sep="\t")
    focus = assign.merge(
        pd.read_csv(analysis_dir / "05_tables" / "busco_parental_locus_ranking.tsv", sep="\t")[["locus", "final_rank"]],
        on="locus",
        how="left",
    ).sort_values("final_rank").head(5)

    fig, ax = plt.subplots(figsize=(8.5, 8.0), facecolor="white")
    ax.set_aspect("equal")
    ax.axis("off")

    ring_specs = [
        ("A. quadrilineatus-like", 165, 345, COLORS["quad"]),
        ("A. spinulosporus-like", -15, 165, COLORS["spin"]),
    ]
    for label, start, end, color in ring_specs:
        wedge = Wedge((0, 0), 1.05, start, end, width=0.12, facecolor=color, edgecolor="white", linewidth=1.4)
        ax.add_patch(wedge)
        ang = math.radians((start + end) / 2)
        ax.text(1.25 * math.cos(ang), 1.25 * math.sin(ang), label, ha="center", va="center", fontsize=11, color=color, fontweight="bold")

    sample_slots = {
        "C43_copy1_parent": (0.0, -0.52, "C43 c1", COLORS["c43"]),
        "C43_copy2_parent": (0.0, -0.18, "C43 c2", COLORS["c43"]),
        "C48_copy1_parent": (0.0, 0.18, "C48 c1", COLORS["c48"]),
        "C48_copy2_parent": (0.0, 0.52, "C48 c2", COLORS["c48"]),
    }
    for _, y, label, color in sample_slots.values():
        ax.plot([-0.15, 0.15], [y, y], color="#cccccc", lw=2)
        ax.text(0, y + 0.055, label, ha="center", va="bottom", fontsize=11, color=color, fontweight="bold")

    locus_angles_quad = np.linspace(math.radians(210), math.radians(320), len(focus))
    locus_angles_spin = np.linspace(math.radians(30), math.radians(140), len(focus))

    for idx, (_, row) in enumerate(focus.iterrows()):
        locus = row["locus"]
        for field, (x1, y1, _, sample_color) in sample_slots.items():
            parent = row[field]
            if parent.startswith("quadrilineatus"):
                ang = locus_angles_quad[idx]
                x0, y0 = 0.92 * math.cos(ang), 0.92 * math.sin(ang)
                color = COLORS["quad"]
            else:
                ang = locus_angles_spin[idx]
                x0, y0 = 0.92 * math.cos(ang), 0.92 * math.sin(ang)
                color = COLORS["spin"]
            patch = bezier_patch((x0, y0), (x1, y1), (x0 * 0.65, y0 * 0.65), (x1 * 0.25, y1), color=color, alpha=0.42, lw=2.1)
            ax.add_patch(patch)

        # mark locus positions on the ring
        for ang, color in [(locus_angles_quad[idx], COLORS["quad"]), (locus_angles_spin[idx], COLORS["spin"])]:
            ax.scatter([1.0 * math.cos(ang)], [1.0 * math.sin(ang)], s=24, color=color, zorder=5)

        ax.text(-1.30, 0.90 - idx * 0.12, locus, fontsize=8.5, color="#444444")

    box = FancyBboxPatch((-1.43, 0.73), 0.54, 0.42, boxstyle="round,pad=0.02,rounding_size=0.02", linewidth=0.8, edgecolor="#d7d7d7", facecolor="#fbfbfb")
    ax.add_patch(box)
    ax.text(-1.45, 1.22, "B", fontsize=17, fontweight="bold")
    ax.text(-1.24, 1.22, "Simplified parental assignment ribbons", fontsize=13, fontweight="bold")
    ax.text(-1.30, 1.07, "Top 5 BUSCO loci", fontsize=9, color="#555555", fontweight="bold")
    save_all(fig, outdir / "panel_B_simplified_parental_ribbons")


def build_panel_c(analysis_dir: Path, outdir: Path) -> None:
    files = [
        analysis_dir / "04_figures" / "busco_parental_main_pub" / "01_100165at147545_main_rect.png",
        analysis_dir / "04_figures" / "busco_parental_main_pub" / "02_10018at147545_main_rect.png",
        analysis_dir / "04_figures" / "busco_parental_main_pub" / "03_100292at147545_main_rect.png",
    ]
    imgs = []
    for p in files:
        img = Image.open(p).convert("RGB")
        img = trim_whitespace(img.crop((0, 85, img.width, img.height)))
        imgs.append(img)
    target_w = 1680
    resized = []
    for img in imgs:
        ratio = target_w / img.width
        resized.append(img.resize((target_w, int(img.height * ratio))))
    title_h = 120
    gap = 22
    total_h = title_h + sum(i.height for i in resized) + gap * (len(resized) - 1)
    canvas = Image.new("RGB", (target_w, total_h), "white")
    y = title_h
    for img in resized:
        canvas.paste(img, (0, y))
        y += img.height + gap
    outbase = outdir / "panel_C_busco_parental_trees"
    outbase.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(outbase.with_suffix(".png"))

    fig, ax = plt.subplots(figsize=(12.4, total_h / 205), facecolor="white")
    ax.imshow(canvas)
    ax.axis("off")
    ax.text(20, 48, "C", fontsize=17, fontweight="bold")
    ax.text(80, 48, "Representative BUSCO single-gene trees", fontsize=13, fontweight="bold")
    ax.text(80, 84, "Each isolate shows one copy clustering with A. spinulosporus and one copy clustering with A. quadrilineatus.", fontsize=9, color="#444444")
    legend_items = [
        ("C43", COLORS["c43"]),
        ("C48", COLORS["c48"]),
        ("A. latus", COLORS["alatus"]),
        ("A. spinulosporus", COLORS["spin"]),
        ("A. quadrilineatus", COLORS["quad"]),
        ("A. nidulans", "#2b8a3e"),
    ]
    lx = 1030
    ly = 45
    for label, color in legend_items:
        ax.scatter([lx], [ly], s=24, color=color)
        ax.text(lx + 20, ly + 1, label, fontsize=8.5, color="#333333", va="center")
        lx += 150
    save_all(fig, outbase)


def main() -> int:
    args = parse_args()
    analysis_dir = Path(args.analysis_dir)
    outdir = Path(args.outdir)
    build_panel_a(analysis_dir, outdir)
    build_panel_b(analysis_dir, outdir)
    build_panel_c(analysis_dir, outdir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
