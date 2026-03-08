from __future__ import annotations

import importlib.util
from pathlib import Path

import pandas as pd


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")
MODULE_PATH = ROOT / "scripts" / "make_busco_reference_phylogeny.py"


def load_module():
    spec = importlib.util.spec_from_file_location("make_busco_reference_phylogeny", MODULE_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def sample_reference_set() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {"assembly_accession": "C43", "role": "sample"},
            {"assembly_accession": "C48", "role": "sample"},
            {"assembly_accession": "GCA_013305935.1", "role": "hybrid_control"},
            {"assembly_accession": "GCA_013305975.1", "role": "hybrid_control"},
            {"assembly_accession": "GCA_003574815.1", "role": "parent_spinulosporus"},
            {"assembly_accession": "GCA_013305485.1", "role": "parent_spinulosporus"},
            {"assembly_accession": "GCA_013305525.1", "role": "parent_quadrilineatus"},
            {"assembly_accession": "GCA_041684375.1", "role": "parent_quadrilineatus"},
            {"assembly_accession": "GCA_000011425.1", "role": "nidulans_background"},
            {"assembly_accession": "GCA_000149205.2", "role": "nidulans_background"},
        ]
    )


def test_explain_mode_picks_representative_taxa():
    mod = load_module()
    taxa = mod.choose_taxa(sample_reference_set(), mode="explain")
    assert taxa == {
        "C43",
        "C48",
        "GCA_013305935.1",
        "GCA_003574815.1",
        "GCA_013305525.1",
        "GCA_000011425.1",
    }


def test_replica_mode_keeps_all_taxa():
    mod = load_module()
    refset = sample_reference_set()
    taxa = mod.choose_taxa(refset, mode="replica")
    assert taxa == set(refset["assembly_accession"])


def test_display_name_maps_to_readable_paper_style_labels():
    mod = load_module()
    assert mod.display_name("C43_copy1", "sample") == "A. latus C43, s"
    assert mod.display_name("C48_copy2", "sample") == "A. latus C48, q-like"
    assert mod.display_name("GCA_003574815.1_copy1", "parent_spinulosporus") == "A. spinulosporus NRRL 2395"
    assert mod.display_name("GCA_013305525.1_copy1", "parent_quadrilineatus") == "A. quadrilineatus NRRL 201"
    assert mod.display_name("GCA_000011425.1_copy1", "nidulans_background") == "A. nidulans A4"


def test_replica_mode_uses_wider_layout_and_longer_label_guides():
    mod = load_module()
    cfg = mod.render_config("replica")
    assert cfg["width"] >= 3200
    assert cfg["scale"] >= 10000
    assert cfg["label_margin_left"] >= 60
    assert cfg["internal_line_width"] >= 2
    assert cfg["focus_line_width"] >= 3
    assert cfg["guiding_lines_color"] == mod.COLORS["guide"]
