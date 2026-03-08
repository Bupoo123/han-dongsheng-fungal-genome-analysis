from __future__ import annotations

from dataclasses import asdict

from tools.whole_genome_circos_editor.models import CircosEditorParams, ThemePreset


THEME_PRESETS = {
    "template_like": ThemePreset(
        id="template_like",
        label="Template-like",
        description="Closest to the customer reference.",
        background_color="#efefee",
        outer_palette=("#aa7800", "#7f8a00", "#a19000", "#da0000", "#ff2323", "#ff00bf", "#e9c7cd", "#f59d00"),
        gene_density_color="#71c8ee",
        gc_content_color="#73c47d",
        text_color="#30343c",
        muted_text_color="#66707b",
        font_family="'Iowan Old Style', 'Palatino Linotype', 'Book Antiqua', serif",
        label_mode="horizontal",
        label_density="sparse",
        font_scale=1.0,
        outer_ring_width=30.0,
        histogram_width=92.0,
        gc_track_offset=52.0,
        track_gap=18.0,
    ),
    "clean_journal": ThemePreset(
        id="clean_journal",
        label="Clean journal",
        description="Restrained paper-style setting.",
        background_color="#fbfbf8",
        outer_palette=("#6d7f91", "#859868", "#9d7d56", "#a44a3f", "#b9745f", "#7e6b8f", "#b9c2ca", "#d0a968"),
        gene_density_color="#7cb7d6",
        gc_content_color="#6da66f",
        text_color="#22262e",
        muted_text_color="#66707b",
        font_family="'Source Serif 4', 'Palatino Linotype', 'Book Antiqua', serif",
        label_mode="horizontal",
        label_density="main",
        font_scale=0.95,
        outer_ring_width=26.0,
        histogram_width=84.0,
        gc_track_offset=48.0,
        track_gap=16.0,
    ),
    "soft_clinical": ThemePreset(
        id="soft_clinical",
        label="Soft clinical",
        description="Gentle report-facing palette.",
        background_color="#f2f0eb",
        outer_palette=("#7a8865", "#9ca76e", "#c2a96d", "#d97869", "#db8f7d", "#ca7fb3", "#d7d1d6", "#c9ad70"),
        gene_density_color="#89c9e8",
        gc_content_color="#8bc58d",
        text_color="#2d3139",
        muted_text_color="#707985",
        font_family="'Avenir Next', 'Helvetica Neue', sans-serif",
        label_mode="horizontal",
        label_density="sparse",
        font_scale=1.0,
        outer_ring_width=28.0,
        histogram_width=88.0,
        gc_track_offset=54.0,
        track_gap=18.0,
    ),
    "high_contrast": ThemePreset(
        id="high_contrast",
        label="High contrast",
        description="Sharper palette for presentation.",
        background_color="#f6f7f8",
        outer_palette=("#7b5a00", "#708100", "#ae8c00", "#c20000", "#ff2c2c", "#df00b1", "#d9bec7", "#ff9b00"),
        gene_density_color="#4eb4e2",
        gc_content_color="#4aa65a",
        text_color="#181b22",
        muted_text_color="#525a67",
        font_family="'IBM Plex Sans', 'Avenir Next', sans-serif",
        label_mode="horizontal",
        label_density="sparse",
        font_scale=1.0,
        outer_ring_width=31.0,
        histogram_width=95.0,
        gc_track_offset=52.0,
        track_gap=19.0,
    ),
}


def theme_payload() -> dict[str, dict[str, object]]:
    return {theme_id: asdict(theme) for theme_id, theme in THEME_PRESETS.items()}


def resolve_params(raw: dict | None) -> tuple[CircosEditorParams, ThemePreset]:
    merged = CircosEditorParams.from_dict(raw)
    theme = THEME_PRESETS.get(merged.theme_id, THEME_PRESETS["template_like"])
    params = CircosEditorParams(
        theme_id=theme.id,
        label_mode=raw.get("label_mode", theme.label_mode) if raw else theme.label_mode,
        label_density=raw.get("label_density", theme.label_density) if raw else theme.label_density,
        font_scale=float(raw.get("font_scale", theme.font_scale)) if raw else theme.font_scale,
        outer_ring_width=float(raw.get("outer_ring_width", theme.outer_ring_width)) if raw else theme.outer_ring_width,
        histogram_width=float(raw.get("histogram_width", theme.histogram_width)) if raw else theme.histogram_width,
        gc_track_offset=float(raw.get("gc_track_offset", theme.gc_track_offset)) if raw else theme.gc_track_offset,
        track_gap=float(raw.get("track_gap", theme.track_gap)) if raw else theme.track_gap,
        title_dx=float(raw.get("title_dx", 0.0)) if raw else 0.0,
        title_dy=float(raw.get("title_dy", 0.0)) if raw else 0.0,
        width=int(raw.get("width", 1200)) if raw else 1200,
        height=int(raw.get("height", 1200)) if raw else 1200,
    )
    return params, theme
