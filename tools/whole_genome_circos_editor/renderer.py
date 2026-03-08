from __future__ import annotations

import csv
import math
from functools import lru_cache
from pathlib import Path

from tools.whole_genome_circos_editor.models import CircosEditorParams
from tools.whole_genome_circos_editor.sample_registry import SAMPLE_REGISTRY
from tools.whole_genome_circos_editor.themes import resolve_params


def polar_to_cart(cx: float, cy: float, radius: float, angle: float) -> tuple[float, float]:
    return cx + radius * math.cos(angle), cy + radius * math.sin(angle)


def annular_sector_path(cx: float, cy: float, inner_r: float, outer_r: float, start: float, end: float) -> str:
    x1, y1 = polar_to_cart(cx, cy, outer_r, start)
    x2, y2 = polar_to_cart(cx, cy, outer_r, end)
    x3, y3 = polar_to_cart(cx, cy, inner_r, end)
    x4, y4 = polar_to_cart(cx, cy, inner_r, start)
    large = 1 if end - start > math.pi else 0
    return (
        f"M {x1:.2f} {y1:.2f} "
        f"A {outer_r:.2f} {outer_r:.2f} 0 {large} 1 {x2:.2f} {y2:.2f} "
        f"L {x3:.2f} {y3:.2f} "
        f"A {inner_r:.2f} {inner_r:.2f} 0 {large} 0 {x4:.2f} {y4:.2f} Z"
    )


def polyline_points(cx: float, cy: float, radius_points: list[tuple[float, float]]) -> str:
    return " ".join(
        f"{polar_to_cart(cx, cy, radius, angle)[0]:.2f},{polar_to_cart(cx, cy, radius, angle)[1]:.2f}"
        for angle, radius in radius_points
    )


@lru_cache(maxsize=8)
def load_track_rows(track_path: str) -> list[dict[str, str]]:
    with Path(track_path).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def label_indices(mode: str, total: int) -> set[int]:
    if mode == "all":
        return set(range(total))
    if mode == "main":
        return set(range(min(total, 12)))
    return set(idx for idx in range(total) if idx % 2 == 0 or idx < 8)


def render_svg(sample: str, raw_params: CircosEditorParams | dict | None = None) -> str:
    params, theme = resolve_params(raw_params if isinstance(raw_params, dict) else (raw_params.__dict__ if raw_params else None))
    config = SAMPLE_REGISTRY[sample]
    rows = load_track_rows(str(config.track_path))

    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        grouped.setdefault(row["seqid"], []).append(row)
    ordered = sorted(grouped, key=lambda seqid: int(grouped[seqid][0]["contig_rank"]))

    width = params.width
    height = params.height
    margin = 80
    cx = width / 2
    cy = height / 2
    outer_r = min(width, height) * 0.43
    inner_r = outer_r - params.outer_ring_width
    hist_outer = inner_r - params.track_gap
    hist_inner = hist_outer - params.histogram_width
    gc_base = hist_inner - params.gc_track_offset
    gc_span = 54 * params.font_scale
    total_bp = sum(int(grouped[seqid][0]["contig_length"]) for seqid in ordered)
    gap = math.radians(2.0)
    usable = 2 * math.pi - gap * len(ordered)
    starts = {}
    current = -math.pi / 2
    for seqid in ordered:
        span = usable * int(grouped[seqid][0]["contig_length"]) / total_bp
        starts[seqid] = (current, current + span)
        current += span + gap

    max_gene = max(int(row["gene_density"]) for row in rows) or 1
    label_show = label_indices(params.label_density, len(ordered))
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="-{margin} -{margin} {width + 2 * margin} {height + 2 * margin}">',
        f'<rect width="{width}" height="{height}" fill="{theme.background_color}"/>',
        '<g id="outer-ring">',
    ]
    for idx, seqid in enumerate(ordered):
        contig_rows = grouped[seqid]
        start, end = starts[seqid]
        parts.append(
            f'<path d="{annular_sector_path(cx, cy, inner_r, outer_r, start, end)}" '
            f'fill="{theme.outer_palette[idx % len(theme.outer_palette)]}" stroke="{theme.background_color}" stroke-width="6"/>'
        )
        if idx in label_show:
            mid = (start + end) / 2
            tx, ty = polar_to_cart(cx, cy, outer_r + 34, mid)
            rotation = 0
            if params.label_mode in {"arc", "angled"}:
                rotation = math.degrees(mid) + 90
                if 90 < (rotation % 360) < 270:
                    rotation += 180
            parts.append(
                f'<text id="chr-label-Chr{idx + 1}" x="{tx:.2f}" y="{ty:.2f}" fill="{theme.text_color}" '
                f'font-family="{theme.font_family}" font-size="{15 * params.font_scale:.1f}" '
                f'text-anchor="middle" dominant-baseline="middle" transform="rotate({rotation:.2f} {tx:.2f} {ty:.2f})">'
                f'Chr{idx + 1}</text>'
            )
    parts.append("</g>")

    parts.append('<g id="gene-density-track">')
    for seqid in ordered:
        contig_rows = grouped[seqid]
        start, end = starts[seqid]
        contig_len = int(contig_rows[0]["contig_length"])
        span = end - start
        for row in contig_rows:
            mid_bp = (int(row["start"]) + int(row["end"])) / 2
            theta = start + span * (mid_bp / contig_len)
            density = int(row["gene_density"]) / max_gene
            bar_outer = hist_inner + params.histogram_width * density
            x1, y1 = polar_to_cart(cx, cy, hist_inner, theta)
            x2, y2 = polar_to_cart(cx, cy, bar_outer, theta)
            parts.append(
                f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                f'stroke="{theme.gene_density_color}" stroke-width="2.1" stroke-linecap="round"/>'
            )
    parts.append("</g>")

    parts.append(
        f'<circle cx="{cx}" cy="{cy}" r="{gc_base + gc_span + 12:.2f}" fill="none" stroke="{theme.background_color}" stroke-width="14"/>'
    )
    parts.append('<g id="gc-content-track">')
    for seqid in ordered:
        contig_rows = grouped[seqid]
        start, end = starts[seqid]
        contig_len = int(contig_rows[0]["contig_length"])
        span = end - start
        pts = []
        for row in contig_rows:
            mid_bp = (int(row["start"]) + int(row["end"])) / 2
            theta = start + span * (mid_bp / contig_len)
            radius = gc_base + gc_span * float(row["gc_fraction"])
            pts.append((theta, radius))
        parts.append(
            f'<polyline points="{polyline_points(cx, cy, pts)}" fill="none" '
            f'stroke="{theme.gc_content_color}" stroke-width="3" stroke-linecap="round" stroke-linejoin="round"/>'
        )
    parts.append("</g>")

    parts.append(
        f'<text x="{cx}" y="{cy - 6}" fill="{theme.gene_density_color}" font-family="{theme.font_family}" '
        f'font-size="{28 * params.font_scale:.1f}" text-anchor="middle">Gene density</text>'
    )
    parts.append(
        f'<text x="{cx}" y="{cy + 30}" fill="{theme.gc_content_color}" font-family="{theme.font_family}" '
        f'font-size="{28 * params.font_scale:.1f}" text-anchor="middle">GC content</text>'
    )
    parts.append(
        f'<text id="figure-title" class="draggable-title" x="{cx + params.title_dx:.2f}" y="{90 + params.title_dy:.2f}" fill="{theme.text_color}" font-family="{theme.font_family}" '
        f'font-size="{40 * params.font_scale:.1f}" text-anchor="middle" data-base-x="{cx:.2f}" data-base-y="90">{sample}</text>'
    )
    parts.append("</svg>")
    return "".join(parts)
