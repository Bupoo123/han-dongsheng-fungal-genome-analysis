# C43/C48 Panel B Editor Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Build a local C43/C48-specific SVG editor that loads the existing heavy macrosynteny panel B figures, lets the user adjust bounded presentation parameters, previews changes live, and exports PNG output.

**Architecture:** Use a small Python backend to serve the existing SVG assets and handle export-safe file output, plus a plain HTML/CSS/JavaScript frontend for the live preview and controls. The core logic sits in an SVG adapter module that parses the current figures, applies controlled group-level transforms and style updates, and returns adjusted SVG markup for preview/export.

**Tech Stack:** Python 3 standard library server, Python XML/SVG parsing, plain HTML/CSS/JavaScript, browser SVG rendering, pytest.

---

### Task 1: Inspect the current SVG structure and define editable mappings

**Files:**
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/scripts/inspect_panelb_svg.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/config/element_map.json`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_svg_mapping.py`

**Step 1: Write the failing test**

```python
def test_detects_required_editable_groups():
    mapping = build_panelb_mapping(sample="C43")
    assert "root" in mapping
    assert "sample_region" in mapping
    assert "parent_regions" in mapping
```

**Step 2: Run test to verify it fails**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_svg_mapping.py -v`
Expected: FAIL because mapping builder does not exist yet.

**Step 3: Write minimal implementation**

- Add a small inspection script that parses the current `SVG` files
- Identify stable editable element groups or fallback selector rules
- Save the discovered mapping shape to `tools/panelb_editor/config/element_map.json`
- Add a Python helper `build_panelb_mapping()` consumed by tests

**Step 4: Run test to verify it passes**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_svg_mapping.py -v`
Expected: PASS

**Step 5: Commit**

```bash
git add tests/test_panelb_svg_mapping.py scripts/inspect_panelb_svg.py tools/panelb_editor/config/element_map.json
git commit -m "feat: map editable panelb svg groups"
```

### Task 2: Build the SVG adapter for parameter application

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/svg_adapter.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/models.py`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_svg_adapter.py`

**Step 1: Write the failing test**

```python
def test_apply_rotation_and_color_updates_svg():
    updated = apply_panelb_params(sample="C43", params={
        "figure_rotation": 180,
        "link_color_a": "#ff0000",
    })
    assert "rotate(180" in updated
    assert "#ff0000" in updated
```

**Step 2: Run test to verify it fails**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_svg_adapter.py -v`
Expected: FAIL because adapter module does not exist yet.

**Step 3: Write minimal implementation**

- Define a typed parameter model with defaults matching the current figures
- Load the source `SVG`
- Clone and mutate the relevant groups/styles based on the requested params
- Return adjusted SVG markup

**Step 4: Run test to verify it passes**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_svg_adapter.py -v`
Expected: PASS

**Step 5: Commit**

```bash
git add tools/panelb_editor/models.py tools/panelb_editor/svg_adapter.py tests/test_panelb_svg_adapter.py
git commit -m "feat: add panelb svg adapter"
```

### Task 3: Add a local backend for asset loading and export

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/server.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/export.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/exports/.gitkeep`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_server.py`

**Step 1: Write the failing test**

```python
def test_server_returns_default_svg_payload(client):
    response = client.get("/api/figure/C43")
    assert response.status_code == 200
    assert "svg" in response.json()
```

**Step 2: Run test to verify it fails**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_server.py -v`
Expected: FAIL because server endpoints do not exist yet.

**Step 3: Write minimal implementation**

- Build a small HTTP server with endpoints for:
  - listing available figures
  - returning default params + source SVG
  - exporting adjusted PNG
  - optionally exporting adjusted SVG
- Keep dependencies minimal
- Save exports in `tools/panelb_editor/exports/`

**Step 4: Run test to verify it passes**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_server.py -v`
Expected: PASS

**Step 5: Commit**

```bash
git add tools/panelb_editor/server.py tools/panelb_editor/export.py tools/panelb_editor/exports/.gitkeep tests/test_panelb_server.py
git commit -m "feat: add panelb editor backend"
```

### Task 4: Build the frontend editor UI

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/static/index.html`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/static/styles.css`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/static/app.js`
- Test: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_frontend_smoke.py`

**Step 1: Write the failing test**

```python
def test_index_contains_required_controls():
    html = load_index_html()
    assert "figure_rotation" in html
    assert "font_family" in html
    assert "Export PNG" in html
```

**Step 2: Run test to verify it fails**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_frontend_smoke.py -v`
Expected: FAIL because the frontend files do not exist yet.

**Step 3: Write minimal implementation**

- Build a two-column UI with live preview and a control sidebar
- Add controls for the agreed semi-fine parameter set
- Load defaults on startup
- Apply updates live and call export endpoint when needed

**Step 4: Run test to verify it passes**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_frontend_smoke.py -v`
Expected: PASS

**Step 5: Commit**

```bash
git add tools/panelb_editor/static/index.html tools/panelb_editor/static/styles.css tools/panelb_editor/static/app.js tests/test_panelb_frontend_smoke.py
git commit -m "feat: add panelb editor frontend"
```

### Task 5: Add a launcher and user documentation

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/run_panelb_editor.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/README.md`
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/09_heavy_macrosynteny/README.md`

**Step 1: Write the failing test**

```python
def test_launcher_has_default_host_and_port():
    config = read_launcher_defaults()
    assert config["host"] == "127.0.0.1"
    assert isinstance(config["port"], int)
```

**Step 2: Run test to verify it fails**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_launcher.py -v`
Expected: FAIL because launcher does not exist yet.

**Step 3: Write minimal implementation**

- Add a simple launcher script for the local app
- Document how to start the editor and where exports are written
- Add a short note in the heavy macrosynteny README pointing users to the editor

**Step 4: Run test to verify it passes**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_launcher.py -v`
Expected: PASS

**Step 5: Commit**

```bash
git add tools/panelb_editor/run_panelb_editor.py tools/panelb_editor/README.md output/analysis/c43_c48/09_heavy_macrosynteny/README.md
git commit -m "docs: add panelb editor launcher and usage"
```

### Task 6: Verify end-to-end behavior

**Files:**
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_svg_adapter.py`
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_server.py`
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_frontend_smoke.py`

**Step 1: Add end-to-end verification cases**

```python
def test_export_png_creates_output_file(tmp_path):
    output = export_png(sample="C43", params={"figure_rotation": 180}, output_dir=tmp_path)
    assert output.exists()
    assert output.suffix == ".png"
```

**Step 2: Run the focused test suite**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_panelb_*.py -v`
Expected: PASS

**Step 3: Run a manual smoke test**

Run: `python /Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/run_panelb_editor.py`
Expected: local server starts and serves the editor UI.

**Step 4: Export a manual PNG**

- Open the editor
- Rotate the selected figure so the sample half-ring sits at the bottom
- Click `Export PNG`
- Confirm the file is written to `tools/panelb_editor/exports/`

**Step 5: Commit**

```bash
git add tests/test_panelb_svg_adapter.py tests/test_panelb_server.py tests/test_panelb_frontend_smoke.py
git commit -m "test: verify panelb editor end-to-end flow"
```
