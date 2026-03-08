#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path
import re

import pandas as pd
from ete3 import Tree
from ete3.treeview import TreeStyle, NodeStyle, TextFace


os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Render BUSCO trees into publication-style figures")
    p.add_argument("--manifest", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--mode", choices=["main_rect", "extended_rect", "extended_circular"], required=True)
    p.add_argument("--label-map-out", required=True)
    return p.parse_args()


def family_key(label: str) -> str:
    base = label.split("_copy")[0]
    if base == "C43":
        return "C43"
    if base == "C48":
        return "C48"
    if base.startswith("GCA_000149205.2") or base.startswith("GCA_000011425.1"):
        return "NIDULANS"
    if base.startswith("GCA_013305"):
        return "A_LAT_013305"
    if base.startswith("GCA_041682"):
        return "A_LAT_041682"
    if base.startswith("GCA_041684"):
        return "A_LAT_041684"
    return "OTHER"


def display_name(label: str) -> str:
    base, copy = label.split("_copy")
    copy_text = f"c{copy}"
    if base == "C43":
        return f"C43_{copy_text}"
    if base == "C48":
        return f"C48_{copy_text}"
    if base == "GCA_013305935.1":
        return f"MO46149_{copy_text}"
    short = base.replace("GCA_", "").replace(".1", "").replace(".2", "")
    return f"{short[-6:]}_{copy_text}"


def colors(label: str) -> tuple[str, str]:
    fam = family_key(label)
    if fam == "C43":
        return "#c43d4b", "#f4d8dc"
    if fam == "C48":
        return "#2f6db3", "#d9e7f8"
    if fam == "NIDULANS":
        return "#2b8a3e", "#d8f0dd"
    if fam == "A_LAT_013305":
        return "#6b8e23", "#e5edd2"
    if fam == "A_LAT_041682":
        return "#2c8c7b", "#d5ece7"
    if fam == "A_LAT_041684":
        return "#b8791f", "#f4e3c8"
    return "#555555", "#efefef"


def branch_style(label: str) -> NodeStyle:
    fg, _ = colors(label)
    ns = NodeStyle()
    ns["size"] = 0
    ns["vt_line_color"] = "#5c6670"
    ns["hz_line_color"] = "#5c6670"
    ns["vt_line_width"] = 2
    ns["hz_line_width"] = 2
    if label.startswith("C43") or label.startswith("C48"):
        ns["hz_line_color"] = fg
        ns["vt_line_color"] = fg
        ns["hz_line_width"] = 3
        ns["vt_line_width"] = 3
    return ns


def load_full_label_map(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            mapping[row["short_label"]] = row["full_label"]
    return mapping


def layout_factory(mode: str):
    def layout(node):
        if node.is_leaf():
            label = node.name
            fg, bg = colors(label)
            face = TextFace(display_name(label), fsize=10 if mode == "main_rect" else 8, fgcolor=fg)
            face.background.color = bg
            face.margin_left = 4
            face.margin_right = 4
            face.margin_top = 1
            face.margin_bottom = 1
            node.add_face(face, column=0, position="aligned")
        else:
            support = getattr(node, "support", None)
            if support and float(support) >= 80:
                sface = TextFace(str(int(round(float(support)))), fsize=7, fgcolor="#6f7f92")
                node.add_face(sface, column=0, position="branch-top")
    return layout


def render_one(treefile: Path, outbase: Path, mode: str) -> None:
    nwk = treefile.read_text().strip()
    nwk = re.sub(r"\)(\d+(?:\.\d+)?)/(\d+(?:\.\d+)?):", r")\2:", nwk)
    tree = Tree(nwk, format=0)
    for node in tree.traverse():
        node.set_style(branch_style(node.name if node.name else ""))
    ts = TreeStyle()
    ts.show_leaf_name = False
    ts.scale = 80
    ts.show_scale = False
    ts.branch_vertical_margin = 10 if mode == "main_rect" else 5
    ts.min_leaf_separation = 4
    ts.margin_left = 20
    ts.margin_right = 20
    ts.margin_top = 20
    ts.margin_bottom = 20
    ts.layout_fn = layout_factory(mode)
    ts.mode = "c" if mode == "extended_circular" else "r"
    if mode == "extended_circular":
        ts.arc_start = -180
        ts.arc_span = 360
        ts.optimal_scale_level = "full"
        ts.root_opening_factor = 0.35
        width = 2200
        units = "px"
    elif mode == "extended_rect":
        width = 2400
        units = "px"
    else:
        width = 1800
        units = "px"
    outbase.parent.mkdir(parents=True, exist_ok=True)
    tree.render(str(outbase.with_suffix(".png")), tree_style=ts, w=width, units=units, dpi=220)
    tree.render(str(outbase.with_suffix(".pdf")), tree_style=ts, w=width, units=units, dpi=220)
    tree.render(str(outbase.with_suffix(".svg")), tree_style=ts, w=width, units=units, dpi=220)


def main() -> int:
    args = parse_args()
    manifest = pd.read_csv(args.manifest, sep="\t")
    outdir = Path(args.outdir)
    rows = []
    for _, row in manifest.iterrows():
        locus = str(row["locus"])
        treefile = Path(row["treefile"])
        label_map = load_full_label_map(Path(row["label_map"]))
        outbase = outdir / f"{int(row['final_rank']):02d}_{locus}_{args.mode}"
        render_one(treefile, outbase, args.mode)
        for short_label, full_label in label_map.items():
            rows.append(
                {
                    "locus": locus,
                    "render_mode": args.mode,
                    "display_label": display_name(short_label),
                    "short_label": short_label,
                    "full_label": full_label,
                }
            )
    write_tsv(Path(args.label_map_out), rows, ["locus", "render_mode", "display_label", "short_label", "full_label"])
    return 0


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


if __name__ == "__main__":
    raise SystemExit(main())
