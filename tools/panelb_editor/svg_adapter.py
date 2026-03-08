from __future__ import annotations

import copy
import xml.etree.ElementTree as ET
from typing import Dict, Tuple

from tools.panelb_editor.models import PanelBParams
from tools.panelb_editor.svg_mapping import COLOR_KEYS, SAMPLE_FILES

SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"
ET.register_namespace("", SVG_NS)
ET.register_namespace("xlink", XLINK_NS)

NS = f"{{{SVG_NS}}}"
LABEL_GROUP_NAMES = [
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


def _parse_viewbox_center(root: ET.Element) -> Tuple[float, float]:
    view_box = root.attrib.get("viewBox", "0 0 612 612").split()
    min_x, min_y, width, height = map(float, view_box)
    return min_x + width / 2.0, min_y + height / 2.0


def _top_level_groups(root: ET.Element) -> list[ET.Element]:
    return [node for node in root if node.tag == f"{NS}g"]


def _label_group_map(root: ET.Element) -> Dict[str, ET.Element]:
    use_groups = [group for group in _top_level_groups(root) if sum(1 for _ in group.iter(f"{NS}use")) > 0]
    return {name: group for name, group in zip(LABEL_GROUP_NAMES, use_groups[-9:])}


def _group_center(group: ET.Element) -> Tuple[float, float]:
    xs = []
    ys = []
    for use in group.iter(f"{NS}use"):
        x = use.attrib.get("x")
        y = use.attrib.get("y")
        if x is not None:
            xs.append(float(x))
        if y is not None:
            ys.append(float(y))
    if not xs or not ys:
        return 306.0, 306.0
    return (min(xs) + max(xs)) / 2.0, (min(ys) + max(ys)) / 2.0


def _set_group_transform(
    group: ET.Element,
    scale: float,
    dx: float,
    dy: float,
    label_id: str,
) -> None:
    cx, cy = _group_center(group)
    group.attrib["id"] = f"label-{label_id}"
    transforms = []
    if dx or dy:
        transforms.append(f"translate({dx} {dy})")
    if scale != 1.0:
        transforms.append(f"translate({cx} {cy}) scale({scale}) translate({-cx} {-cy})")
    if transforms:
        existing = group.attrib.get("transform", "").strip()
        group.attrib["transform"] = f"{existing} {' '.join(transforms)}".strip()
    elif "transform" in group.attrib:
        del group.attrib["transform"]


def _set_group_visibility(group: ET.Element, visible: bool) -> None:
    style = group.attrib.get("style", "")
    parts = [part.strip() for part in style.split(";") if part.strip()]
    parts = [part for part in parts if not part.startswith("display:")]
    if not visible:
        parts.append("display:none")
    if parts:
        group.attrib["style"] = "; ".join(parts)
    elif "style" in group.attrib:
        del group.attrib["style"]


def _replace_colors(root: ET.Element, params: PanelBParams) -> None:
    replacements = {
        COLOR_KEYS["quadrilineatus_like"]: params.quadrilineatus_like,
        COLOR_KEYS["spinulosporus_like"]: params.spinulosporus_like,
        COLOR_KEYS["sample_name"]: params.sample_name_color,
        COLOR_KEYS["background"]: params.background_color,
        COLOR_KEYS["black"]: "rgb(0%, 0%, 0%)",
        COLOR_KEYS["gray"]: "rgb(40%, 40%, 40%)",
    }
    for node in root.iter():
        fill = node.attrib.get("fill")
        stroke = node.attrib.get("stroke")
        if fill in replacements:
            node.attrib["fill"] = replacements[fill]
        if stroke == COLOR_KEYS["background"]:
            node.attrib["stroke"] = params.stroke_color


def _wrap_plot_children(root: ET.Element, transform: str) -> None:
    plot_wrapper = ET.Element(f"{NS}g", {"id": "panelb-plot-root"})
    if transform:
        plot_wrapper.attrib["transform"] = transform

    children = list(root)
    keep = []
    label_groups = []
    plot_children = []
    for child in children:
        if child.tag == f"{NS}defs":
            keep.append(child)
            continue
        if child.tag == f"{NS}g" and child.attrib.get("id", "").startswith("label-"):
            label_groups.append(child)
            continue
        plot_children.append(child)

    root[:] = keep + [plot_wrapper] + label_groups
    for child in plot_children:
        plot_wrapper.append(child)


def _apply_label_controls(root: ET.Element, params: PanelBParams) -> None:
    label_groups = _label_group_map(root)
    if "top_title" in label_groups:
        _set_group_transform(
            label_groups["top_title"],
            params.global_label_scale,
            params.top_title_dx,
            params.top_title_dy,
            "top_title",
        )
        _set_group_visibility(label_groups["top_title"], params.show_top_title)
    if "top_subtitle" in label_groups:
        _set_group_transform(
            label_groups["top_subtitle"],
            params.global_label_scale,
            params.top_subtitle_dx,
            params.top_subtitle_dy,
            "top_subtitle",
        )
        _set_group_visibility(label_groups["top_subtitle"], params.show_top_subtitle)
    if "parent_left" in label_groups:
        _set_group_transform(
            label_groups["parent_left"],
            params.global_label_scale * params.parent_label_scale,
            params.parent_left_dx,
            params.parent_left_dy,
            "parent_left",
        )
    if "parent_right" in label_groups:
        _set_group_transform(
            label_groups["parent_right"],
            params.global_label_scale * params.parent_label_scale,
            params.parent_right_dx,
            params.parent_right_dy,
            "parent_right",
        )
    if "sample_name" in label_groups:
        _set_group_transform(
            label_groups["sample_name"],
            params.global_label_scale * params.sample_label_scale,
            params.sample_name_dx,
            params.sample_name_dy,
            "sample_name",
        )
    for key in ("bottom_line_1", "bottom_line_2", "bottom_line_3", "bottom_line_4"):
        if key in label_groups:
            _set_group_transform(
                label_groups[key],
                params.global_label_scale * params.notes_label_scale,
                params.notes_dx,
                params.notes_dy,
                key,
            )
            _set_group_visibility(label_groups[key], params.show_notes)


def apply_panelb_params(sample: str, params: Dict[str, object] | None = None) -> str:
    svg_path = SAMPLE_FILES[sample]
    root = ET.parse(svg_path).getroot()
    root = copy.deepcopy(root)
    parsed = PanelBParams.from_dict(params)
    _apply_label_controls(root, parsed)
    _replace_colors(root, parsed)
    cx, cy = _parse_viewbox_center(root)
    rotation = parsed.figure_rotation
    transform = f"rotate({float(rotation)} {cx} {cy})" if rotation else ""
    _wrap_plot_children(root, transform)
    return ET.tostring(root, encoding="unicode")
