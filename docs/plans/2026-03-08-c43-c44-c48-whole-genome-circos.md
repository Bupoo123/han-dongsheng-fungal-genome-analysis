# C43 C44 C48 Whole-Genome Circos Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Build a reproducible pipeline that generates whole-genome circular summary plots for `C43`, `C44`, and `C48`, with outer contig rings, `gene density`, and `GC content`.

**Architecture:** Reuse the existing draft-annotation route for `C44`, normalize all sample annotations to one schema, compute fixed-window track tables from fasta plus `gff3`, and render one circular plot per sample from the derived tables. Keep plotting inputs and outputs in a dedicated directory so figures can be rerun after threshold or style adjustments.

**Tech Stack:** Python, existing project scripts, `augustus`-style draft annotation workflow already used in this project, `matplotlib` or existing plotting libraries available in the environment, shell utilities

---

### Task 1: Inspect and lock the reusable annotation inputs

**Files:**
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/docs/plans/2026-03-08-c43-c44-c48-whole-genome-circos.md`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/metadata/sample_inputs.tsv`

**Step 1: Write the failing test**

```python
from pathlib import Path
import csv

def test_sample_inputs_manifest_has_three_samples(tmp_path):
    manifest = tmp_path / "sample_inputs.tsv"
    rows = list(csv.DictReader(manifest.open(), delimiter="\t"))
    assert [row["sample"] for row in rows] == ["C43", "C44", "C48"]
```

**Step 2: Run test to verify it fails**

Run: `pytest tests/test_whole_genome_circos.py::test_sample_inputs_manifest_has_three_samples -v`
Expected: FAIL because the manifest and test scaffolding do not exist yet.

**Step 3: Write minimal implementation**

Create a manifest TSV with exact assembly and annotation paths for `C43`, `C44`, and `C48`, marking `C44` annotation as pending draft generation.

**Step 4: Run test to verify it passes**

Run: `pytest tests/test_whole_genome_circos.py::test_sample_inputs_manifest_has_three_samples -v`
Expected: PASS

**Step 5: Commit**

```bash
git add tests/test_whole_genome_circos.py output/analysis/whole_genome_circos/metadata/sample_inputs.tsv docs/plans/2026-03-08-c43-c44-c48-whole-genome-circos.md
git commit -m "test: lock whole-genome circos sample inputs"
```

### Task 2: Generate and normalize `C44` draft annotation

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/annotations/C44.pred.gff3`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/annotations/C44.pred.faa`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/annotations/C44.norm.gff3`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/logs/C44_annotation_method.txt`
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/scripts/normalize_augustus_annotation.py`

**Step 1: Write the failing test**

```python
from pathlib import Path

def test_c44_normalized_annotation_has_gene_features():
    path = Path("output/analysis/whole_genome_circos/annotations/C44.norm.gff3")
    assert path.exists()
    gene_count = 0
    for line in path.open():
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) > 2 and cols[2] == "gene":
            gene_count += 1
    assert gene_count > 100
```

**Step 2: Run test to verify it fails**

Run: `pytest tests/test_whole_genome_circos.py::test_c44_normalized_annotation_has_gene_features -v`
Expected: FAIL because `C44.norm.gff3` does not exist yet.

**Step 3: Write minimal implementation**

Run the same draft annotation route used for the existing sample annotations, then normalize the resulting `gff3` into the same `gene` feature layout used by `C43.norm.gff3` and `C48.norm.gff3`.

**Step 4: Run test to verify it passes**

Run: `pytest tests/test_whole_genome_circos.py::test_c44_normalized_annotation_has_gene_features -v`
Expected: PASS

**Step 5: Commit**

```bash
git add output/analysis/whole_genome_circos/annotations/C44.pred.gff3 output/analysis/whole_genome_circos/annotations/C44.pred.faa output/analysis/whole_genome_circos/annotations/C44.norm.gff3 output/analysis/whole_genome_circos/logs/C44_annotation_method.txt scripts/normalize_augustus_annotation.py tests/test_whole_genome_circos.py
git commit -m "feat: add C44 draft annotation for whole-genome circos"
```

### Task 3: Build fixed-window track generation

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/scripts/build_whole_genome_circos_tracks.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/tests/test_whole_genome_circos.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/tracks/C43.windows.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/tracks/C44.windows.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/tracks/C48.windows.tsv`

**Step 1: Write the failing test**

```python
from pathlib import Path
import csv

def test_window_tracks_include_gene_density_and_gc_fraction():
    path = Path("output/analysis/whole_genome_circos/tracks/C43.windows.tsv")
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    assert {"sample", "seqid", "start", "end", "gene_density", "gc_fraction"} <= set(rows[0])
```

**Step 2: Run test to verify it fails**

Run: `pytest tests/test_whole_genome_circos.py::test_window_tracks_include_gene_density_and_gc_fraction -v`
Expected: FAIL because the track builder and output tables do not exist yet.

**Step 3: Write minimal implementation**

Implement a script that:
- parses fasta contigs
- filters contigs below `100000` bp
- bins each retained contig into `10000` bp windows
- computes `gc_fraction`
- counts overlapping normalized gene features per window as `gene_density`
- writes one TSV per sample

**Step 4: Run test to verify it passes**

Run: `python scripts/build_whole_genome_circos_tracks.py --sample C43 --sample C44 --sample C48`

Run: `pytest tests/test_whole_genome_circos.py::test_window_tracks_include_gene_density_and_gc_fraction -v`
Expected: PASS

**Step 5: Commit**

```bash
git add scripts/build_whole_genome_circos_tracks.py tests/test_whole_genome_circos.py output/analysis/whole_genome_circos/tracks
git commit -m "feat: add whole-genome circos track builder"
```

### Task 4: Render the circular plots

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/scripts/render_whole_genome_circos.py`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/figures/C43_whole_genome_circos.png`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/figures/C44_whole_genome_circos.png`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/figures/C48_whole_genome_circos.png`

**Step 1: Write the failing test**

```python
from pathlib import Path

def test_circos_png_outputs_exist_for_all_samples():
    for sample in ["C43", "C44", "C48"]:
        path = Path(f"output/analysis/whole_genome_circos/figures/{sample}_whole_genome_circos.png")
        assert path.exists()
        assert path.stat().st_size > 10000
```

**Step 2: Run test to verify it fails**

Run: `pytest tests/test_whole_genome_circos.py::test_circos_png_outputs_exist_for_all_samples -v`
Expected: FAIL because the renderer and PNG outputs do not exist yet.

**Step 3: Write minimal implementation**

Implement a renderer that:
- reads the per-sample track TSV
- lays out retained contigs around a circle
- draws an outer colored ideogram
- draws blue histogram bars for `gene_density`
- draws a green line for `gc_fraction`
- writes PNG output sized for direct report insertion

**Step 4: Run test to verify it passes**

Run: `python scripts/render_whole_genome_circos.py --sample C43 --sample C44 --sample C48`

Run: `pytest tests/test_whole_genome_circos.py::test_circos_png_outputs_exist_for_all_samples -v`
Expected: PASS

**Step 5: Commit**

```bash
git add scripts/render_whole_genome_circos.py output/analysis/whole_genome_circos/figures tests/test_whole_genome_circos.py
git commit -m "feat: render whole-genome circos plots"
```

### Task 5: Verify consistency and produce delivery-ready outputs

**Files:**
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/metadata/sample_inputs.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/logs/render_summary.tsv`

**Step 1: Write the failing test**

```python
from pathlib import Path
import csv

def test_render_summary_records_three_samples():
    path = Path("output/analysis/whole_genome_circos/logs/render_summary.tsv")
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    assert len(rows) == 3
    assert {row["sample"] for row in rows} == {"C43", "C44", "C48"}
```

**Step 2: Run test to verify it fails**

Run: `pytest tests/test_whole_genome_circos.py::test_render_summary_records_three_samples -v`
Expected: FAIL because the summary file does not exist yet.

**Step 3: Write minimal implementation**

Summarize, per sample:
- retained contig count
- retained assembly size
- normalized gene count
- window size
- contig threshold
- output figure path

**Step 4: Run test to verify it passes**

Run: `python scripts/build_whole_genome_circos_tracks.py --sample C43 --sample C44 --sample C48`

Run: `python scripts/render_whole_genome_circos.py --sample C43 --sample C44 --sample C48`

Run: `pytest tests/test_whole_genome_circos.py -v`
Expected: PASS

**Step 5: Commit**

```bash
git add output/analysis/whole_genome_circos/logs/render_summary.tsv tests/test_whole_genome_circos.py output/analysis/whole_genome_circos/metadata/sample_inputs.tsv
git commit -m "chore: verify whole-genome circos outputs"
```
