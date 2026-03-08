from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List

SVG_NS = "{http://www.w3.org/2000/svg}"
FIGURE_DIR = Path("/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/09_heavy_macrosynteny/figures")
CONFIG_PATH = Path("/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/config/element_map.json")

SAMPLE_FILES = {
    "C43": FIGURE_DIR / "panel_B_C43_heavy.svg",
    "C48": FIGURE_DIR / "panel_B_C48_heavy.svg",
}

COLOR_KEYS = {
    "quadrilineatus_like": "rgb(88.627451%, 29.411765%, 10.588235%)",
    "spinulosporus_like": "rgb(10.980392%, 56.862745%, 81.568627%)",
    "sample_name": "rgb(56.078431%, 17.647059%, 41.960784%)",
    "black": "rgb(0%, 0%, 0%)",
    "gray": "rgb(40%, 40%, 40%)",
    "background": "rgb(100%, 100%, 100%)",
}


def _svg_path(sample: str) -> Path:
    try:
        return SAMPLE_FILES[sample]
    except KeyError as exc:
        raise ValueError(f"Unsupported sample: {sample}") from exc


def _count_colored_elements(root: ET.Element, color: str) -> int:
    count = 0
    for node in root.iter():
        if node.attrib.get("fill") == color or node.attrib.get("stroke") == color:
            count += 1
    return count


def _label_groups(root: ET.Element) -> Dict[str, Dict[str, int]]:
    groups: List[ET.Element] = [node for node in root if node.tag == f"{SVG_NS}g"]
    use_groups = [group for group in groups if sum(1 for _ in group.iter(f"{SVG_NS}use")) > 0]
    if len(use_groups) < 9:
        raise ValueError("Expected at least 9 label groups in the SVG")

    names = [
        "top_title",
        "top_subtitle",
        "parent_left",
        "parent_right",
        "sample_name",
        "bottom_line_1",
        "bottom_line_2",
        "bottom_line_3",
        "bottom_line_4",
    ]
    mapped = {}
    for name, group in zip(names, use_groups[-9:]):
        mapped[name] = {
            "use_count": sum(1 for _ in group.iter(f"{SVG_NS}use")),
            "fill": group.attrib.get("fill", ""),
        }
    return mapped


def build_panelb_mapping(sample: str) -> Dict[str, object]:
    svg_path = _svg_path(sample)
    root = ET.parse(svg_path).getroot()
    mapping = {
        "sample": sample,
        "source": str(svg_path),
        "root": {
            "tag": root.tag.removeprefix(SVG_NS),
            "width": root.attrib.get("width"),
            "height": root.attrib.get("height"),
            "viewBox": root.attrib.get("viewBox"),
        },
        "label_groups": _label_groups(root),
        "color_groups": {
            key: {
                "color": value,
                "matches": _count_colored_elements(root, value),
            }
            for key, value in COLOR_KEYS.items()
            if key in {"quadrilineatus_like", "spinulosporus_like", "sample_name", "background"}
        },
    }
    return mapping


def save_default_mapping(samples: List[str] | None = None) -> Path:
    selected = samples or sorted(SAMPLE_FILES)
    payload = {sample: build_panelb_mapping(sample) for sample in selected}
    CONFIG_PATH.parent.mkdir(parents=True, exist_ok=True)
    CONFIG_PATH.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return CONFIG_PATH
