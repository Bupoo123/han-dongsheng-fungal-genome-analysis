#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
import re
from pathlib import Path

import pandas as pd
from ete3 import Tree
from ete3.treeview import CircleFace, NodeStyle, TextFace, TreeStyle
from PIL import Image

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Render parent-oriented BUSCO trees")
    p.add_argument("--manifest", required=True)
    p.add_argument("--reference-set", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--mode", choices=["main_rect", "extended_rect", "extended_circular"], required=True)
    p.add_argument("--label-map-out", required=True)
    return p.parse_args()


def clean_newick(text: str) -> str:
    return re.sub(r"\)(\d+(?:\.\d+)?)/(\d+(?:\.\d+)?):", r")\2:", text.strip())


def load_roles(reference_set: Path) -> dict[str, str]:
    df = pd.read_csv(reference_set, sep="\t")
    return {str(r["assembly_accession"]): str(r["role"]) for _, r in df.iterrows()}


def role_of_label(label: str, roles: dict[str, str]) -> str:
    return roles.get(label.split("_copy")[0], "other")


def base_color(role: str, label: str) -> tuple[str, str]:
    base = label.split("_copy")[0]
    if base == "C43":
        return "#c43d4b", "#f6d7dc"
    if base == "C48":
        return "#2f6db3", "#dce8f8"
    if role == "hybrid_control":
        return "#6b8e23", "#e8efd5"
    if role == "parent_spinulosporus":
        return "#2c8c7b", "#d8eee9"
    if role == "parent_quadrilineatus":
        return "#b8791f", "#f5e3c8"
    if role == "nidulans_background":
        return "#2b8a3e", "#d9f1de"
    return "#666666", "#efefef"


def display_name(label: str, roles: dict[str, str]) -> str:
    base, copy = label.split("_copy")
    c = f"c{copy}"
    role = roles.get(base, "other")
    if base in {"C43", "C48"}:
        return f"{base} {c}"
    if base == "GCA_013305935.1":
        return f"MO46149 {c}"
    if base == "GCA_013305975.1":
        return f"Lat5975 {c}"
    if base == "GCA_013305995.1":
        return f"Lat5995 {c}"
    if base == "GCA_003574815.1":
        return f"Spi2395 {c}"
    if base == "GCA_013305485.1":
        return f"Spi4060 {c}"
    if base == "GCA_041684855.1":
        return f"Spi4855 {c}"
    if base == "GCA_041684735.1":
        return f"Spi4735 {c}"
    if base == "GCA_041684775.1":
        return f"Spi4775 {c}"
    if base == "GCA_013305525.1":
        return f"Qua201 {c}"
    if base == "GCA_041684375.1":
        return f"Qua4375 {c}"
    if base == "GCA_041684395.1":
        return f"Qua4395 {c}"
    if base == "GCA_000011425.1":
        return f"A4 {c}"
    if base == "GCA_000149205.2":
        return f"A4b {c}"
    if base == "GCA_011074995.1":
        return f"Nid4995 {c}"
    if base == "GCA_011075025.1":
        return f"Nid5025 {c}"
    if base == "GCA_041682675.1":
        return f"Nid2675 {c}"
    short = base.replace("GCA_", "").replace(".", "")
    prefix = {"parent_spinulosporus": "Spi", "parent_quadrilineatus": "Qua", "nidulans_background": "Nid", "hybrid_control": "Lat"}.get(role, "Ref")
    return f"{prefix}{short[-4:]} {c}"


def branch_style(role: str, label: str) -> NodeStyle:
    fg, _ = base_color(role, label)
    ns = NodeStyle()
    ns["size"] = 0
    ns["vt_line_color"] = "#666666"
    ns["hz_line_color"] = "#666666"
    ns["vt_line_width"] = 1
    ns["hz_line_width"] = 1
    if label.startswith("C43") or label.startswith("C48") or role == "hybrid_control":
        ns["vt_line_color"] = fg
        ns["hz_line_color"] = fg
        ns["vt_line_width"] = 2
        ns["hz_line_width"] = 2
    return ns


def load_full_label_map(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            mapping[row["short_label"]] = row["full_label"]
    return mapping


def add_legend(ts: TreeStyle) -> None:
    legend = [
        ("C43", "#c43d4b"),
        ("C48", "#2f6db3"),
        ("A. latus", "#6b8e23"),
        ("A. spinulosporus", "#2c8c7b"),
        ("A. quadrilineatus", "#b8791f"),
        ("A. nidulans", "#2b8a3e"),
    ]
    for idx, (text, color) in enumerate(legend):
        ts.legend.add_face(CircleFace(7, color, style="circle"), column=idx * 2)
        ts.legend.add_face(TextFace(f" {text} ", fsize=7, fgcolor="#333333"), column=idx * 2 + 1)


def root_tree(tree: Tree, roles: dict[str, str]) -> None:
    nid_leaves = [leaf for leaf in tree.iter_leaf_names() if role_of_label(leaf, roles) == "nidulans_background"]
    if len(nid_leaves) >= 2:
        tree.set_outgroup(tree.get_common_ancestor(nid_leaves))
    elif len(nid_leaves) == 1:
        tree.set_outgroup(tree & nid_leaves[0])
    tree.ladderize()


def layout_factory(mode: str, roles: dict[str, str]):
    def layout(node):
        if node.is_leaf():
            role = role_of_label(node.name, roles)
            fg, _ = base_color(role, node.name)
            is_focus = node.name.startswith("C43") or node.name.startswith("C48") or role == "hybrid_control"
            node.add_face(CircleFace(9 if is_focus else 7, fg, style="circle"), column=0, position="aligned")
            face = TextFace(display_name(node.name, roles), fsize=10 if mode == "main_rect" else 8, fgcolor=fg if is_focus else "#2f2f2f")
            face.margin_left = 6
            face.margin_right = 2
            if is_focus:
                face.bold = True
            node.add_face(face, column=1, position="aligned")
        else:
            support = getattr(node, "support", None)
            if support:
                val = float(support)
                if val >= 95:
                    node.add_face(CircleFace(6, "#4f5d73", style="circle"), column=0, position="branch-top")
                elif val >= 80:
                    node.add_face(CircleFace(5, "#9aa5b1", style="circle"), column=0, position="branch-top")
    return layout


def render_one(treefile: Path, outbase: Path, mode: str, roles: dict[str, str]) -> None:
    tree = Tree(clean_newick(treefile.read_text()), format=0)
    root_tree(tree, roles)
    for node in tree.traverse():
        role = role_of_label(node.name, roles) if node.name else "other"
        node.set_style(branch_style(role, node.name if node.name else ""))
    ts = TreeStyle()
    ts.show_leaf_name = False
    ts.show_scale = False
    ts.force_topology = True
    ts.scale = 120 if mode == "main_rect" else 110
    ts.layout_fn = layout_factory(mode, roles)
    ts.branch_vertical_margin = 12 if mode == "main_rect" else 6
    ts.min_leaf_separation = 4
    ts.margin_left = 24
    ts.margin_right = 24
    ts.margin_top = 18
    ts.margin_bottom = 18
    add_legend(ts)
    if mode == "extended_circular":
        ts.mode = "c"
        ts.arc_start = -180
        ts.arc_span = 360
        ts.optimal_scale_level = "full"
        ts.root_opening_factor = 0.35
        width = 2400
    elif mode == "extended_rect":
        ts.mode = "r"
        width = 2700
    else:
        ts.mode = "r"
        width = 2200
    outbase.parent.mkdir(parents=True, exist_ok=True)
    for ext in ["png", "pdf", "svg"]:
        target = outbase.with_suffix(f".{ext}")
        tree.render(str(target), tree_style=ts, w=width, units="px", dpi=220)
        if ext == "png":
            ensure_white_background(target)


def ensure_white_background(path: Path) -> None:
    img = Image.open(path)
    if img.mode != "RGBA":
        img = img.convert("RGBA")
    bg = Image.new("RGBA", img.size, (255, 255, 255, 255))
    bg.alpha_composite(img)
    bg.convert("RGB").save(path)


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main() -> int:
    args = parse_args()
    roles = load_roles(Path(args.reference_set))
    manifest = pd.read_csv(args.manifest, sep="\t")
    rows = []
    outdir = Path(args.outdir)
    for _, row in manifest.iterrows():
        locus = str(row["locus"])
        rank = int(row["final_rank"])
        treefile = Path(str(row["treefile"]))
        label_map = load_full_label_map(Path(str(row["label_map"])))
        outbase = outdir / f"{rank:02d}_{locus}_{args.mode}"
        render_one(treefile, outbase, args.mode, roles)
        for short, full in label_map.items():
            rows.append(
                {
                    "locus": locus,
                    "render_mode": args.mode,
                    "display_label": display_name(short, roles),
                    "short_label": short,
                    "full_label": full,
                    "role": role_of_label(short, roles),
                }
            )
    write_tsv(Path(args.label_map_out), rows, ["locus", "render_mode", "display_label", "short_label", "full_label", "role"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
