# Whole-Genome Circos Editor Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Build a local HTML editor for the `C43`, `C44`, and `C48` whole-genome circos figures so users can switch samples, apply publication-style presets, tune a small set of layout controls, preview live, and export polished PNG/SVG outputs.

**Architecture:** Create a dedicated `tools/whole_genome_circos_editor` app parallel to the existing `panelb_editor`, but render from the track TSV inputs rather than patching an existing SVG. The backend will load fixed sample manifests and theme presets, render SVG from params on demand, and serve a lightweight frontend that exposes only whole-figure controls and theme selection.

**Tech Stack:** Python 3, Flask, HTML/CSS/JavaScript, existing circos track TSV outputs, `matplotlib`-free SVG string rendering for live preview, existing export pattern from `tools/panelb_editor`

---

### Task 1: Define the editor data model and fixed sample registry

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/__init__.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/models.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/sample_registry.py`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py`

**Step 1: Write the failing test**

```python
from tools.whole_genome_circos_editor.sample_registry import SAMPLE_REGISTRY

def test_sample_registry_lists_three_fixed_samples():
    assert sorted(SAMPLE_REGISTRY) == ["C43", "C44", "C48"]
    assert SAMPLE_REGISTRY["C43"].track_path.endswith("C43.windows.tsv")
```

**Step 2: Run test to verify it fails**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_sample_registry_lists_three_fixed_samples -v`
Expected: FAIL because the editor module does not exist yet.

**Step 3: Write minimal implementation**

Create:
- a dataclass for fixed sample metadata
- a dataclass for editor params
- a sample registry mapping `C43/C44/C48` to the generated track files and export prefixes

**Step 4: Run test to verify it passes**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_sample_registry_lists_three_fixed_samples -v`
Expected: PASS

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/__init__.py /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/models.py /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/sample_registry.py /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py
git commit -m "feat: add whole-genome circos editor registry"
```

### Task 2: Add theme presets and compact label/layout controls

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/themes.py`
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/models.py`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py`

**Step 1: Write the failing test**

```python
from tools.whole_genome_circos_editor.themes import THEME_PRESETS

def test_theme_presets_include_template_like_and_clean_journal():
    assert {"template_like", "clean_journal", "soft_clinical", "high_contrast"} <= set(THEME_PRESETS)
    assert THEME_PRESETS["template_like"].label_mode == "horizontal"
```

**Step 2: Run test to verify it fails**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_theme_presets_include_template_like_and_clean_journal -v`
Expected: FAIL because no theme module exists yet.

**Step 3: Write minimal implementation**

Define:
- 4 theme presets
- compact params for `label_mode`, `label_density`, `font_scale`, `outer_ring_width`, `histogram_width`, `gc_track_offset`, `track_gap`, `background`, and the theme palette

**Step 4: Run test to verify it passes**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_theme_presets_include_template_like_and_clean_journal -v`
Expected: PASS

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/themes.py /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/models.py /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py
git commit -m "feat: add whole-genome circos editor theme presets"
```

### Task 3: Build SVG rendering from track TSV

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/renderer.py`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py`

**Step 1: Write the failing test**

```python
from tools.whole_genome_circos_editor.models import CircosEditorParams
from tools.whole_genome_circos_editor.renderer import render_svg

def test_render_svg_returns_svg_with_tracks():
    svg = render_svg("C43", CircosEditorParams())
    assert "<svg" in svg
    assert "gene-density-track" in svg
    assert "gc-content-track" in svg
```

**Step 2: Run test to verify it fails**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_render_svg_returns_svg_with_tracks -v`
Expected: FAIL because the renderer does not exist yet.

**Step 3: Write minimal implementation**

Implement SVG rendering that:
- loads one sample track TSV from the fixed registry
- lays out retained contigs
- applies label mode and label density rules
- draws outer ring, histogram, and GC line
- emits semantic group ids/classes for frontend updates

**Step 4: Run test to verify it passes**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_render_svg_returns_svg_with_tracks -v`
Expected: PASS

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/renderer.py /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py
git commit -m "feat: add whole-genome circos svg renderer"
```

### Task 4: Add Flask server and export endpoints

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/server.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/export.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/run_whole_genome_circos_editor.py`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py`

**Step 1: Write the failing test**

```python
from tools.whole_genome_circos_editor.server import create_app

def test_editor_api_returns_default_figure():
    app = create_app()
    client = app.test_client()
    response = client.get("/api/figure/C43")
    assert response.status_code == 200
    payload = response.get_json()
    assert payload["sample"] == "C43"
    assert "template_like" in payload["themes"]
```

**Step 2: Run test to verify it fails**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_editor_api_returns_default_figure -v`
Expected: FAIL because the Flask app does not exist yet.

**Step 3: Write minimal implementation**

Create endpoints:
- `GET /`
- `GET /api/figures`
- `GET /api/figure/<sample>`
- `POST /api/render/<sample>`
- `POST /api/export/png/<sample>`
- `POST /api/export/svg/<sample>`
- `POST /api/export/open-dir`

Reuse the export-folder pattern from `panelb_editor`.

**Step 4: Run test to verify it passes**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_editor_api_returns_default_figure -v`
Expected: PASS

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/server.py /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/export.py /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/run_whole_genome_circos_editor.py /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py
git commit -m "feat: add whole-genome circos editor backend"
```

### Task 5: Build the frontend UI with preset-driven controls

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/index.html`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/app.js`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/styles.css`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py`

**Step 1: Write the failing test**

```python
from pathlib import Path

def test_editor_static_html_mentions_theme_controls():
    html = Path("/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/index.html").read_text()
    assert "Template-like" in html
    assert "Label Mode" in html
    assert "Export PNG" in html
```

**Step 2: Run test to verify it fails**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_editor_static_html_mentions_theme_controls -v`
Expected: FAIL because the frontend files do not exist yet.

**Step 3: Write minimal implementation**

Create a UI with:
- sample selector
- theme selector
- label mode selector
- label density selector
- font scale selector
- geometric sliders for ring and track spacing
- export buttons
- large preview pane

Use a restrained research-oriented visual language close to the customer template.

**Step 4: Run test to verify it passes**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_editor_static_html_mentions_theme_controls -v`
Expected: PASS

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/index.html /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/app.js /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/static/styles.css /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py
git commit -m "feat: add whole-genome circos editor frontend"
```

### Task 6: Verify editor workflow end to end

**Files:**
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/README.md`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py`

**Step 1: Write the failing test**

```python
from tools.whole_genome_circos_editor.server import create_app

def test_render_endpoint_applies_theme_change():
    app = create_app()
    client = app.test_client()
    response = client.post("/api/render/C43", json={"params": {"theme_id": "clean_journal"}})
    assert response.status_code == 200
    payload = response.get_json()
    assert "svg" in payload
    assert payload["theme_id"] == "clean_journal"
```

**Step 2: Run test to verify it fails**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py::test_render_endpoint_applies_theme_change -v`
Expected: FAIL until the server merges preset params and returns the chosen theme id.

**Step 3: Write minimal implementation**

Finalize:
- theme merge behavior
- README startup instructions
- export directory handling
- sample/theme switching behavior

**Step 4: Run test to verify it passes**

Run: `python3 -m pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py -v`
Expected: PASS

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor/README.md /Users/bupoo/Github/知识库/韩东升项目/tools/whole_genome_circos_editor /Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos_editor.py
git commit -m "chore: verify whole-genome circos editor workflow"
```
