from pathlib import Path


def test_sample_registry_lists_three_fixed_samples():
    from tools.whole_genome_circos_editor.sample_registry import SAMPLE_REGISTRY

    assert sorted(SAMPLE_REGISTRY) == ["C43", "C44", "C48"]
    assert str(SAMPLE_REGISTRY["C43"].track_path).endswith("C43.windows.tsv")


def test_theme_presets_include_template_like_and_clean_journal():
    from tools.whole_genome_circos_editor.themes import THEME_PRESETS

    assert {"template_like", "clean_journal", "soft_clinical", "high_contrast"} <= set(THEME_PRESETS)
    assert THEME_PRESETS["template_like"].label_mode == "horizontal"


def test_render_svg_returns_svg_with_tracks():
    from tools.whole_genome_circos_editor.models import CircosEditorParams
    from tools.whole_genome_circos_editor.renderer import render_svg

    svg = render_svg("C43", CircosEditorParams())
    assert "<svg" in svg
    assert "gene-density-track" in svg
    assert "gc-content-track" in svg


def test_render_svg_adds_extra_canvas_margin_for_chr_labels():
    from tools.whole_genome_circos_editor.models import CircosEditorParams
    from tools.whole_genome_circos_editor.renderer import render_svg

    svg = render_svg("C43", CircosEditorParams())
    assert 'viewBox="-80 -80 1360 1360"' in svg
    assert 'id="chr-label-Chr8"' in svg


def test_editor_api_returns_default_figure():
    from tools.whole_genome_circos_editor.server import create_app

    app = create_app()
    client = app.test_client()
    response = client.get("/api/figure/C43")
    assert response.status_code == 200
    payload = response.get_json()
    assert payload["sample"] == "C43"
    assert "template_like" in payload["themes"]


def test_editor_static_html_mentions_theme_controls():
    html = Path(
        "/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/index.html"
    ).read_text()
    assert "Template-like" in html
    assert "Label Mode" in html
    assert "Export PNG" in html


def test_editor_static_js_supports_title_dragging():
    js = Path(
        "/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/app.js"
    ).read_text()
    assert "figure-title" in js
    assert "pointerdown" in js
    assert "pointermove" in js


def test_render_endpoint_applies_theme_change():
    from tools.whole_genome_circos_editor.server import create_app

    app = create_app()
    client = app.test_client()
    response = client.post("/api/render/C43", json={"params": {"theme_id": "clean_journal"}})
    assert response.status_code == 200
    payload = response.get_json()
    assert "svg" in payload
    assert payload["theme_id"] == "clean_journal"
