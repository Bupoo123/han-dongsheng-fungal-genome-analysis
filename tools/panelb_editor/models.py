from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Any


@dataclass(frozen=True)
class PanelBParams:
    figure_rotation: float = 0.0
    global_label_scale: float = 1.0
    parent_label_scale: float = 1.0
    sample_label_scale: float = 1.0
    notes_label_scale: float = 1.0
    top_title_dx: float = 0.0
    top_title_dy: float = 0.0
    top_subtitle_dx: float = 0.0
    top_subtitle_dy: float = 0.0
    parent_left_dx: float = 0.0
    parent_left_dy: float = 0.0
    parent_right_dx: float = 0.0
    parent_right_dy: float = 0.0
    sample_name_dx: float = 0.0
    sample_name_dy: float = 0.0
    notes_dx: float = 0.0
    notes_dy: float = 0.0
    quadrilineatus_like: str = "rgb(88.627451%, 29.411765%, 10.588235%)"
    spinulosporus_like: str = "rgb(10.980392%, 56.862745%, 81.568627%)"
    sample_name_color: str = "rgb(56.078431%, 17.647059%, 41.960784%)"
    stroke_color: str = "rgb(100%, 100%, 100%)"
    background_color: str = "rgb(100%, 100%, 100%)"
    show_top_title: bool = True
    show_top_subtitle: bool = True
    show_notes: bool = True

    @classmethod
    def from_dict(cls, raw: Dict[str, Any] | None) -> "PanelBParams":
        if not raw:
            return cls()
        allowed = {field: raw[field] for field in cls.__dataclass_fields__ if field in raw}
        return cls(**allowed)
