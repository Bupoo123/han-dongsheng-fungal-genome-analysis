from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict


@dataclass(frozen=True)
class ThemePreset:
    id: str
    label: str
    description: str
    background_color: str
    outer_palette: tuple[str, ...]
    gene_density_color: str
    gc_content_color: str
    text_color: str
    muted_text_color: str
    font_family: str
    label_mode: str
    label_density: str
    font_scale: float
    outer_ring_width: float
    histogram_width: float
    gc_track_offset: float
    track_gap: float


@dataclass(frozen=True)
class CircosEditorParams:
    theme_id: str = "template_like"
    label_mode: str = "horizontal"
    label_density: str = "sparse"
    font_scale: float = 1.0
    outer_ring_width: float = 30.0
    histogram_width: float = 92.0
    gc_track_offset: float = 52.0
    track_gap: float = 18.0
    title_dx: float = 0.0
    title_dy: float = 0.0
    width: int = 1200
    height: int = 1200

    @classmethod
    def from_dict(cls, raw: Dict[str, Any] | None) -> "CircosEditorParams":
        if not raw:
            return cls()
        allowed = {field: raw[field] for field in cls.__dataclass_fields__ if field in raw}
        return cls(**allowed)
