#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
from matplotlib.patches import FancyBboxPatch
from PIL import Image, ImageDraw, ImageFont, ImageOps
from pycirclize import Circos


COLORS = {
    "hybrid": "#8f2d6b",
    "spin": "#1f8ed6",
    "quad": "#d94a1e",
    "nid": "#7a7a7a",
    "c43": "#c43d4b",
    "c48": "#2f6db3",
    "alatus": "#6b8e23",
}

TITLE_FONT = "/System/Library/Fonts/Supplemental/Arial.ttf"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build hybrid-style A/B/C panels using mature plotting libraries")
    p.add_argument("--analysis-dir", required=True)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def save_plotly(fig: go.Figure, outbase: Path, width: int, height: int) -> None:
    outbase.parent.mkdir(parents=True, exist_ok=True)
    fig.write_image(str(outbase.with_suffix(".png")), width=width, height=height, scale=2)
    fig.write_image(str(outbase.with_suffix(".pdf")), width=width, height=height, scale=2)
    fig.write_html(str(outbase.with_suffix(".html")), include_plotlyjs="cdn")


def parse_busco_summary(path: Path) -> dict[str, float]:
    payload = json.loads(path.read_text())
    one_line = payload["results"]["one_line_summary"]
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


def trim_whitespace(img: Image.Image, border: int = 20) -> Image.Image:
    bg = Image.new(img.mode, img.size, "white")
    diff = ImageOps.invert(ImageOps.autocontrast(Image.blend(img.convert("RGB"), bg.convert("RGB"), 0.0)))
    bbox = diff.getbbox()
    if bbox is None:
        return img
    left = max(bbox[0] - border, 0)
    top = max(bbox[1] - border, 0)
    right = min(bbox[2] + border, img.width)
    bottom = min(bbox[3] + border, img.height)
    return img.crop((left, top, right, bottom))


def build_panel_a(analysis_dir: Path, outdir: Path) -> None:
    refset = pd.read_csv(analysis_dir / "05_tables" / "busco_parental_reference_set.tsv", sep="\t")
    candidates = {
        "C43": (COLORS["hybrid"], "A. latus C43"),
        "C48": (COLORS["hybrid"], "A. latus C48"),
        "GCA_013305935.1": (COLORS["hybrid"], "A. latus MO46149"),
        "GCA_003574815.1": (COLORS["spin"], "A. spinulosporus"),
        "GCA_013305525.1": (COLORS["quad"], "A. quadrilineatus"),
        "GCA_000011425.1": (COLORS["nid"], "A. nidulans"),
    }
    rows = []
    for acc, (color, label) in candidates.items():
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
    df = pd.DataFrame(rows)

    fig = go.Figure()
    for _, row in df.iterrows():
        fig.add_trace(
            go.Scatter3d(
                x=[row["assembly_mb"]],
                y=[row["duplicated_count_k"]],
                z=[row["duplicated_pct"]],
                mode="markers+text",
                text=[row["label"]],
                textposition="top center",
                marker=dict(size=8, color=row["color"], line=dict(color="white", width=1)),
                textfont=dict(size=12, color=row["color"]),
                showlegend=False,
            )
        )
    for name, color in [
        ("A. latus hybrids", COLORS["hybrid"]),
        ("A. spinulosporus", COLORS["spin"]),
        ("A. quadrilineatus", COLORS["quad"]),
        ("A. nidulans", COLORS["nid"]),
    ]:
        fig.add_trace(go.Scatter3d(x=[None], y=[None], z=[None], mode="markers", marker=dict(size=8, color=color), name=name))

    fig.update_layout(
        template="simple_white",
        margin=dict(l=0, r=0, t=90, b=0),
        title=dict(
            text="<b>A  Hybrid Genome Overview</b><br><sup>Assembly size, duplicated BUSCO count, and duplicated BUSCO percentage</sup>",
            x=0.03,
            xanchor="left",
            y=0.96,
        ),
        legend=dict(x=0.01, y=0.82, bgcolor="rgba(255,255,255,0)", font=dict(size=12)),
        scene=dict(
            xaxis=dict(title="Assembly size (Mb)", backgroundcolor="rgb(248,248,248)", gridcolor="lightgray"),
            yaxis=dict(title="Duplicated BUSCO count (x10^3)", backgroundcolor="rgb(248,248,248)", gridcolor="lightgray", range=[0, 4.2]),
            zaxis=dict(title="Duplicated BUSCOs (%)", backgroundcolor="rgb(248,248,248)", gridcolor="lightgray", range=[0, 105]),
            camera=dict(eye=dict(x=1.55, y=-1.65, z=1.05)),
            aspectmode="manual",
            aspectratio=dict(x=1.1, y=1.0, z=0.9),
        ),
        font=dict(family="Arial", size=14, color="#303030"),
    )
    save_plotly(fig, outdir / "panel_A_hybrid_overview", width=1500, height=1200)


def build_panel_b(analysis_dir: Path, outdir: Path) -> None:
    assign = pd.read_csv(analysis_dir / "05_tables" / "busco_parental_assignment.tsv", sep="\t")
    rank = pd.read_csv(analysis_dir / "05_tables" / "busco_parental_locus_ranking.tsv", sep="\t")[["locus", "final_rank"]]
    focus = assign.merge(rank, on="locus", how="left").sort_values("final_rank").head(5).reset_index(drop=True)
    n = len(focus)

    sectors = {
        "quad-like": n,
        "C43 c1": n,
        "C43 c2": n,
        "C48 c1": n,
        "C48 c2": n,
        "spin-like": n,
    }
    circos = Circos(sectors, start=-105, end=255, space=4)
    track_map = {}
    for sector in circos.sectors:
        track = sector.add_track((88, 100))
        track.axis(fc={
            "quad-like": COLORS["quad"],
            "spin-like": COLORS["spin"],
            "C43 c1": "#f2f2f2",
            "C43 c2": "#f2f2f2",
            "C48 c1": "#f2f2f2",
            "C48 c2": "#f2f2f2",
        }[sector.name], ec="white", lw=1.2)
        sector.text(
            sector.name,
            r=108,
            size=12 if "like" in sector.name else 11,
            color={
                "quad-like": COLORS["quad"],
                "spin-like": COLORS["spin"],
                "C43 c1": COLORS["c43"],
                "C43 c2": COLORS["c43"],
                "C48 c1": COLORS["c48"],
                "C48 c2": COLORS["c48"],
            }[sector.name],
            fontweight="bold",
        )
        track_map[sector.name] = track

    for idx, row in focus.iterrows():
        slot1 = idx + 0.1
        slot2 = idx + 0.9
        parent_fields = {
            "C43 c1": row["C43_copy1_parent"],
            "C43 c2": row["C43_copy2_parent"],
            "C48 c1": row["C48_copy1_parent"],
            "C48 c2": row["C48_copy2_parent"],
        }
        for sample, parent in parent_fields.items():
            target = "quad-like" if str(parent).startswith("quadrilineatus") else "spin-like"
            link_color = COLORS["quad"] if target == "quad-like" else COLORS["spin"]
            circos.link((sample, slot1, slot2), (target, slot1, slot2), color=link_color, alpha=0.38, lw=1.2)

    fig = circos.plotfig(figsize=(10.2, 8.6))
    ax = fig.axes[0]
    fig.text(0.08, 0.95, "B", fontsize=18, fontweight="bold", ha="left", va="top")
    fig.text(0.12, 0.95, "Simplified Parental Assignment Ribbons", fontsize=15, fontweight="bold", ha="left", va="top")
    fig.text(0.12, 0.915, "Top 5 BUSCO loci with copy-to-parent assignment", fontsize=10.5, color="#666666", ha="left", va="top")
    box = FancyBboxPatch((0.73, 0.71), 0.22, 0.20, boxstyle="round,pad=0.02,rounding_size=0.02", linewidth=0.8, edgecolor="#d7d7d7", facecolor="#fbfbfb", transform=fig.transFigure)
    ax.add_patch(box)
    fig.text(0.755, 0.875, "Top 5 BUSCO loci", fontsize=10.5, fontweight="bold", color="#555555", ha="left", va="top")
    for i, locus in enumerate(focus["locus"].tolist()):
        fig.text(0.755, 0.84 - i * 0.034, locus, fontsize=8.6, color="#505050", ha="left", va="top")
    outbase = outdir / "panel_B_simplified_parental_ribbons"
    outbase.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outbase.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(outbase.with_suffix(".pdf"), dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(outbase.with_suffix(".svg"), dpi=300, bbox_inches="tight", facecolor="white")


def build_panel_c(analysis_dir: Path, outdir: Path) -> None:
    files = [
        analysis_dir / "04_figures" / "busco_parental_main_pub" / "01_100165at147545_main_rect.png",
        analysis_dir / "04_figures" / "busco_parental_main_pub" / "02_10018at147545_main_rect.png",
        analysis_dir / "04_figures" / "busco_parental_main_pub" / "03_100292at147545_main_rect.png",
    ]
    imgs = [trim_whitespace(Image.open(p).convert("RGB").crop((0, 85, Image.open(p).width, Image.open(p).height))) for p in files]
    target_w = 1680
    resized = []
    for img in imgs:
        ratio = target_w / img.width
        resized.append(img.resize((target_w, int(img.height * ratio))))
    title_h = 150
    gap = 28
    side_pad = 70
    total_h = title_h + sum(i.height for i in resized) + gap * (len(resized) - 1) + 40
    canvas = Image.new("RGB", (target_w + side_pad * 2, total_h), "white")
    draw = ImageDraw.Draw(canvas)
    panel_font = ImageFont.truetype(TITLE_FONT, 34)
    title_font = ImageFont.truetype(TITLE_FONT, 30)
    subtitle_font = ImageFont.truetype(TITLE_FONT, 18)
    index_font = ImageFont.truetype(TITLE_FONT, 18)
    draw.text((48, 24), "C", fill="#303030", font=panel_font)
    draw.text((90, 22), "Representative BUSCO Parental Trees", fill="#303030", font=title_font)
    draw.text((90, 62), "Three loci showing C43/C48 copies clustering with different parental branches", fill="#666666", font=subtitle_font)
    y = title_h
    for idx, img in enumerate(resized, start=1):
        draw.text((32, y + 8), str(idx), fill="#6f6f6f", font=index_font)
        canvas.paste(img, (side_pad, y))
        y += img.height + gap
    outbase = outdir / "panel_C_busco_parental_trees"
    outbase.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(outbase.with_suffix(".png"))
    canvas.save(outbase.with_suffix(".pdf"))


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
