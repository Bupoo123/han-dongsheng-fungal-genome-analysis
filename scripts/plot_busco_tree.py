#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from Bio import Phylo


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Plot BUSCO treefile to PNG/PDF")
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--title", default="")
    return p.parse_args()


def shorten(label: str) -> str:
    parts = label.split("|")
    head = parts[0]
    if head in {"C43", "C48"}:
        return label.replace("|", "\n")
    if head.startswith("GCA_"):
        return head
    return head


def color_for(label: str) -> str:
    if label.startswith("C43"):
        return "#b23a48"
    if label.startswith("C48"):
        return "#1d6996"
    if label.startswith("GCA_000149205.2") or label.startswith("GCA_000011425.1"):
        return "#0f8554"
    return "#555555"


def main() -> int:
    args = parse_args()
    tree = Phylo.read(args.input, "newick")
    terminals = tree.get_terminals()
    fig_h = max(5, len(terminals) * 0.6)
    fig, ax = plt.subplots(figsize=(10, fig_h))
    label_map = {term.name: shorten(term.name) for term in terminals}
    Phylo.draw(
        tree,
        do_show=False,
        axes=ax,
        label_func=lambda clade: label_map.get(clade.name, clade.name) if clade.name else None,
    )
    ax.set_title(args.title or Path(args.input).stem, fontsize=12)
    for text in ax.texts:
        original = next((k for k, v in label_map.items() if v == text.get_text()), "")
        text.set_color(color_for(original))
        text.set_fontsize(9)
    fig.tight_layout()
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
