from tools.panelb_editor.svg_adapter import apply_panelb_params
from tools.panelb_editor.export_inline import inline_svg_uses


def test_inline_svg_uses_removes_use_tags_and_keeps_labels():
    svg = apply_panelb_params('C43', {'figure_rotation': 180})
    flattened = inline_svg_uses(svg)
    assert '<use' not in flattened
    assert 'label-top_title' in flattened
    assert 'label-sample_name' in flattened
    assert '<path' in flattened
