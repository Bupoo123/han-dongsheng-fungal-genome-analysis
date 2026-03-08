import xml.etree.ElementTree as ET

from tools.panelb_editor.svg_adapter import apply_panelb_params


def test_apply_rotation_and_color_updates_svg():
    updated = apply_panelb_params(
        sample="C43",
        params={
            "figure_rotation": 180,
            "quadrilineatus_like": "#ff0000",
            "spinulosporus_like": "#0000ff",
            "sample_label_scale": 1.4,
        },
    )
    assert 'id="panelb-plot-root"' in updated
    assert 'rotate(180.0 306.0 306.0)' in updated
    assert '#ff0000' in updated
    assert '#0000ff' in updated
    assert 'id="label-sample_name"' in updated
    assert 'scale(1.4)' in updated


def test_rotation_does_not_wrap_label_groups():
    updated = apply_panelb_params(sample="C43", params={"figure_rotation": 180})
    root = ET.fromstring(updated)
    ns = {'svg': 'http://www.w3.org/2000/svg'}
    plot_root = root.find("svg:g[@id='panelb-plot-root']", ns)
    assert plot_root is not None
    label_group = root.find("svg:g[@id='label-top_title']", ns)
    assert label_group is not None
    assert label_group not in list(plot_root)


def test_label_translation_is_applied_without_rotating_labels():
    updated = apply_panelb_params(
        sample="C43",
        params={
            "figure_rotation": 180,
            "sample_name_dx": 24,
            "sample_name_dy": -12,
        },
    )
    assert 'id="label-sample_name"' in updated
    assert 'translate(24 -12)' in updated
