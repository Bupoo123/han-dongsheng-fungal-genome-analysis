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


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")

COLORS = {
    "s_like": "#4d8fd6",
    "q_like": "#d95459",
    "focus_s": "#2f6db3",
    "focus_q": "#c43d4b",
    "background": "#1e1e1e",
    "muted": "#8d8d8d",
    "guide": "#cfcfcf",
    "branch": "#707070",
}

DISPLAY_MAP = {
    "GCA_013305935.1": "A. latus MO46149",
    "GCA_013305975.1": "A. latus CI 5975",
    "GCA_013305995.1": "A. latus CI 5995",
    "GCA_003574815.1": "A. spinulosporus NRRL 2395",
    "GCA_013305485.1": "A. spinulosporus CI 4060",
    "GCA_041684735.1": "A. spinulosporus CI 4735",
    "GCA_041684775.1": "A. spinulosporus CI 4775",
    "GCA_041684855.1": "A. spinulosporus CI 4855",
    "GCA_013305525.1": "A. quadrilineatus NRRL 201",
    "GCA_041684375.1": "A. quadrilineatus CI 4375",
    "GCA_041684395.1": "A. quadrilineatus CI 4395",
    "GCA_000011425.1": "A. nidulans A4",
    "GCA_000149205.2": "A. nidulans MO46149-b",
    "GCA_011074995.1": "A. nidulans CI 4995",
    "GCA_011075025.1": "A. nidulans CI 5025",
    "GCA_041682675.1": "A. nidulans CI 2675",
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Render C43/C48 BUSCO phylogeny in explain and replica styles")
    p.add_argument("--analysis-dir", required=True)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def clean_newick(text: str) -> str:
    return re.sub(r"\)(\d+(?:\.\d+)?)/(\d+(?:\.\d+)?):", r")\2:", text.strip())


def choose_taxa(reference_set: pd.DataFrame, mode: str) -> set[str]:
    if mode == "replica":
        return set(reference_set["assembly_accession"])
    kept = {"C43", "C48", "GCA_013305935.1"}
    preferred = {
        "parent_spinulosporus": "GCA_003574815.1",
        "parent_quadrilineatus": "GCA_013305525.1",
        "nidulans_background": "GCA_000011425.1",
    }
    for role, accession in preferred.items():
        if accession in set(reference_set["assembly_accession"]):
            kept.add(accession)
        else:
            subset = reference_set.loc[reference_set["role"] == role, "assembly_accession"]
            if not subset.empty:
                kept.add(str(subset.iloc[0]))
    return kept


def base_accession(short_label: str) -> str:
    return short_label.rsplit("_copy", 1)[0]


def copy_index(short_label: str) -> int:
    return int(short_label.rsplit("_copy", 1)[1])


def display_name(short_label: str, role: str) -> str:
    base = base_accession(short_label)
    if role in {"sample", "hybrid_control"}:
        subtype = "s" if copy_index(short_label) == 1 else "q-like"
        if base == "C43":
            return f"A. latus C43, {subtype}"
        if base == "C48":
            return f"A. latus C48, {subtype}"
        return f"{DISPLAY_MAP.get(base, 'A. latus')}, {subtype}"
    return DISPLAY_MAP.get(base, base)


def role_color(short_label: str, role: str) -> str:
    if role in {"sample", "hybrid_control"}:
        is_focus = base_accession(short_label) in {"C43", "C48"}
        if copy_index(short_label) == 1:
            return COLORS["focus_s"] if is_focus else COLORS["s_like"]
        return COLORS["focus_q"] if is_focus else COLORS["q_like"]
    return COLORS["background"]


def is_focus(short_label: str) -> bool:
    return base_accession(short_label) in {"C43", "C48"}


def load_label_map(path: Path) -> list[dict[str, str]]:
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_top_locus(analysis_dir: Path) -> dict[str, object]:
    ranking = pd.read_csv(analysis_dir / "05_tables" / "busco_parental_locus_ranking.tsv", sep="\t")
    top = ranking.sort_values(["final_rank", "mean_support"], ascending=[True, False]).iloc[0]
    return {
        "locus": str(top["locus"]),
        "mean_support": float(top["mean_support"]),
        "treefile": analysis_dir / Path(str(top["extended_treefile"])).relative_to("output/analysis/c43_c48"),
        "label_map": analysis_dir / Path(str(top["extended_label_map"])).relative_to("output/analysis/c43_c48"),
    }


def load_reference_set(analysis_dir: Path) -> pd.DataFrame:
    return pd.read_csv(analysis_dir / "05_tables" / "busco_parental_reference_set.tsv", sep="\t")


def selected_leaf_names(rows: list[dict[str, str]], selected_taxa: set[str]) -> list[str]:
    return [row["short_label"] for row in rows if base_accession(row["short_label"]) in selected_taxa]


def root_tree(tree: Tree, role_map: dict[str, str]) -> None:
    nid = [leaf.name for leaf in tree.iter_leaves() if role_map.get(leaf.name) == "nidulans_background"]
    if len(nid) >= 2:
        tree.set_outgroup(tree.get_common_ancestor(nid))
    elif len(nid) == 1:
        tree.set_outgroup(tree & nid[0])
    tree.ladderize()


def branch_style(branch_color: str, color: str, width: int = 1) -> NodeStyle:
    ns = NodeStyle()
    ns["size"] = 0
    ns["vt_line_color"] = branch_color
    ns["hz_line_color"] = branch_color
    ns["vt_line_width"] = width
    ns["hz_line_width"] = width
    if color != COLORS["background"]:
        ns["vt_line_color"] = color
        ns["hz_line_color"] = color
        ns["vt_line_width"] = width + 1
        ns["hz_line_width"] = width + 1
    return ns


def make_layout(mode: str, role_map: dict[str, str]):
    cfg = render_config(mode)

    def layout(node):
        if not node.is_leaf():
            return
        role = role_map[node.name]
        color = role_color(node.name, role)
        dot_size = cfg["focus_dot_size"] if is_focus(node.name) else cfg["dot_size"]
        label_size = cfg["label_size"]
        face = TextFace(display_name(node.name, role), fsize=label_size, fgcolor=color)
        face.margin_left = cfg["label_margin_left"]
        if is_focus(node.name):
            face.bold = True
        node.add_face(CircleFace(dot_size, color, style="circle"), column=0, position="aligned")
        node.add_face(face, column=1, position="aligned")

    return layout


def render_config(mode: str) -> dict[str, object]:
    if mode == "replica":
        return {
            "scale": 14000,
            "branch_vertical_margin": 7,
            "min_leaf_separation": 5,
            "margin_left": 34,
            "margin_right": 30,
            "margin_top": 18,
            "margin_bottom": 28,
            "width": 3600,
            "label_size": 10,
            "label_margin_left": 78,
            "dot_size": 7,
            "focus_dot_size": 11,
            "internal_line_width": 2,
            "focus_line_width": 4,
            "branch_color": COLORS["branch"],
            "guiding_lines_color": COLORS["guide"],
        }
    return {
        "scale": 12000,
        "branch_vertical_margin": 16,
        "min_leaf_separation": 8,
        "margin_left": 32,
        "margin_right": 24,
        "margin_top": 18,
        "margin_bottom": 28,
        "width": 2400,
        "label_size": 12,
        "label_margin_left": 18,
        "dot_size": 7,
        "focus_dot_size": 10,
        "internal_line_width": 1,
        "focus_line_width": 3,
        "branch_color": COLORS["branch"],
        "guiding_lines_color": COLORS["guide"],
    }


def ensure_white_png(path: Path) -> None:
    img = Image.open(path)
    if img.mode != "RGBA":
        img = img.convert("RGBA")
    bg = Image.new("RGBA", img.size, (255, 255, 255, 255))
    bg.alpha_composite(img)
    bg.convert("RGB").save(path)


def render_tree(treefile: Path, label_rows: list[dict[str, str]], selected_taxa: set[str], outbase: Path, mode: str) -> list[str]:
    role_map = {row["short_label"]: row["role"] for row in label_rows}
    cfg = render_config(mode)
    tree = Tree(clean_newick(treefile.read_text()), format=0)
    keep = selected_leaf_names(label_rows, selected_taxa)
    tree.prune(keep, preserve_branch_length=True)
    root_tree(tree, role_map)
    for node in tree.traverse("postorder"):
        if node.is_leaf():
            color = role_color(node.name, role_map[node.name])
            width = cfg["focus_line_width"] if is_focus(node.name) else cfg["internal_line_width"]
        else:
            color = COLORS["background"]
            width = cfg["internal_line_width"]
        node.set_style(branch_style(cfg["branch_color"], color, width))

    ts = TreeStyle()
    ts.show_leaf_name = False
    ts.show_scale = True
    ts.scale = cfg["scale"]
    ts.branch_vertical_margin = cfg["branch_vertical_margin"]
    ts.min_leaf_separation = cfg["min_leaf_separation"]
    ts.margin_left = cfg["margin_left"]
    ts.margin_right = cfg["margin_right"]
    ts.margin_top = cfg["margin_top"]
    ts.margin_bottom = cfg["margin_bottom"]
    ts.show_border = False
    ts.draw_guiding_lines = True
    ts.guiding_lines_type = 2
    ts.guiding_lines_color = cfg["guiding_lines_color"]
    ts.layout_fn = make_layout(mode, role_map)

    width = cfg["width"]
    outbase.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        target = outbase.with_suffix(f".{ext}")
        tree.render(str(target), tree_style=ts, w=width, units="px", dpi=220)
        if ext == "png":
            ensure_white_png(target)
    return [display_name(name, role_map[name]) for name in keep]


def write_notes(path: Path, locus_info: dict[str, object], explain_labels: list[str], replica_labels: list[str]) -> None:
    lines = [
        f"source_locus\t{locus_info['locus']}",
        f"mean_support\t{locus_info['mean_support']}",
        "explain_taxa\t" + " | ".join(explain_labels),
        "replica_taxa\t" + " | ".join(replica_labels),
    ]
    path.write_text("\n".join(lines) + "\n")


def main() -> int:
    args = parse_args()
    analysis_dir = Path(args.analysis_dir)
    outdir = Path(args.outdir)
    refset = load_reference_set(analysis_dir)
    locus_info = load_top_locus(analysis_dir)
    label_rows = load_label_map(Path(locus_info["label_map"]))

    explain_taxa = choose_taxa(refset, mode="explain")
    replica_taxa = choose_taxa(refset, mode="replica")

    explain_labels = render_tree(
        Path(locus_info["treefile"]),
        label_rows,
        explain_taxa,
        outdir / "c43_c48_explain_phylogeny",
        mode="explain",
    )
    replica_labels = render_tree(
        Path(locus_info["treefile"]),
        label_rows,
        replica_taxa,
        outdir / "c43_c48_replica_phylogeny",
        mode="replica",
    )
    write_notes(outdir / "c43_c48_phylogeny_notes.txt", locus_info, explain_labels, replica_labels)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
