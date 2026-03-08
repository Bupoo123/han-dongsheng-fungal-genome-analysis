from tools.panelb_editor.svg_mapping import build_panelb_mapping


def test_detects_required_editable_groups():
    mapping = build_panelb_mapping(sample="C43")
    assert mapping["root"]["tag"] == "svg"
    assert mapping["label_groups"]["top_title"]["use_count"] > 0
    assert mapping["label_groups"]["sample_name"]["use_count"] > 0
    assert mapping["color_groups"]["quadrilineatus_like"]
    assert mapping["color_groups"]["spinulosporus_like"]
