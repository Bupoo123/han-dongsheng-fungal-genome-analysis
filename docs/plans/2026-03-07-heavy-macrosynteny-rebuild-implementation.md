# Heavy Macrosynteny Rebuild Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Rebuild panel B for `C43` and `C48` as high-coverage parental macrosynteny circos figures using upgraded annotation, parent assignment, and block detection instead of the current simplified RBH-based workflow.

**Architecture:** Freeze the current simplified outputs as legacy, then rebuild the panel B pipeline in four layers: annotation normalization, upgraded orthology/parent assignment, macrosynteny block derivation, and publication-style circos rendering. Keep separate strict and display outputs so the customer figure can be dense while the technical package remains auditable.

**Tech Stack:** Python 3, Augustus outputs, BLASTP, TSV-based metadata tables, R (`circlize`, `readr`, `dplyr`), existing workspace scripts under `scripts/`.

---

### Task 1: Freeze Legacy Inputs and Create New Output Tree

**Files:**
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/README.md`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/logs/`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/annotations/`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/orthology/`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/blocks/`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/figures/`

**Step 1: Create output directories**

Run:
```bash
mkdir -p output/analysis/c43_c48/09_heavy_macrosynteny/{logs,annotations,orthology,blocks,figures}
```

Expected: directories exist.

**Step 2: Write README describing purpose and legacy boundary**

Create `output/analysis/c43_c48/09_heavy_macrosynteny/README.md` with:
```markdown
# Heavy Macrosynteny Rebuild

This directory contains the upgraded panel B pipeline.

Legacy simplified outputs remain in:
- `output/analysis/c43_c48/08_synteny_parental/`
- `output/analysis/c43_c48/07_reference_style_panels_R/`

This rebuild replaces the simplified RBH-only panel B for final delivery.
```

**Step 3: Verify directory tree**

Run:
```bash
find output/analysis/c43_c48/09_heavy_macrosynteny -maxdepth 2 -type d | sort
```

Expected: all subdirectories listed.

### Task 2: Rebuild Unified Annotation Inputs

**Files:**
- Create: `scripts/build_heavy_annotation_manifest.py`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/annotations/annotation_manifest.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/annotations/C43.annotation.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/annotations/C48.annotation.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/annotations/SPI.annotation.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/annotations/QUA.annotation.tsv`

**Step 1: Write manifest builder script**

The script must:
1. read the normalized `.meta.tsv` files,
2. standardize columns:
   - `genome`
   - `protein_id`
   - `gene_id`
   - `seqid`
   - `start`
   - `end`
   - `strand`
   - `gene_order`
3. write one per-genome annotation TSV,
4. write a combined manifest TSV.

**Step 2: Run the builder**

Run:
```bash
python3 scripts/build_heavy_annotation_manifest.py
```

Expected: five TSV files created under `09_heavy_macrosynteny/annotations/`.

**Step 3: Verify counts**

Run:
```bash
python3 - <<'PY'
import csv
for name in ['C43','C48','SPI','QUA']:
    path=f'output/analysis/c43_c48/09_heavy_macrosynteny/annotations/{name}.annotation.tsv'
    with open(path) as f:
        n=sum(1 for _ in csv.DictReader(f, delimiter='\\t'))
    print(name, n)
PY
```

Expected: non-zero counts matching source annotation scale.

### Task 3: Upgrade Parent Assignment Beyond Simple RBH

**Files:**
- Create: `scripts/build_heavy_parent_assignment.py`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/orthology/C43.parent_assignment_heavy.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/orthology/C48.parent_assignment_heavy.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/orthology/parent_assignment_summary.tsv`

**Step 1: Write the heavy assignment script**

The script must:
1. read the existing BLAST/RBH-derived tables,
2. keep best hit, second-best hit, bitscore gap, pident, coverage,
3. assign provisional parent,
4. apply neighborhood smoothing across adjacent sample genes on the same scaffold,
5. emit:
   - `strict_parent`
   - `display_parent`
   - `confidence`
   - `confidence_reason`

**Step 2: Run the heavy assignment**

Run:
```bash
python3 scripts/build_heavy_parent_assignment.py --sample C43
python3 scripts/build_heavy_parent_assignment.py --sample C48
```

Expected: two `parent_assignment_heavy.tsv` files and one summary table.

**Step 3: Verify reduction of unassigned display calls**

Run:
```bash
python3 - <<'PY'
import csv, collections
for sample in ['C43','C48']:
    path=f'output/analysis/c43_c48/09_heavy_macrosynteny/orthology/{sample}.parent_assignment_heavy.tsv'
    c=collections.Counter()
    with open(path) as f:
        for row in csv.DictReader(f, delimiter='\\t'):
            c[row['display_parent']]+=1
    print(sample, dict(c))
PY
```

Expected: `display_parent` coverage broader than the current strict RBH result.

### Task 4: Derive Strict and Display Macrosynteny Blocks

**Files:**
- Create: `scripts/derive_heavy_macrosynteny_blocks.py`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/blocks/C43.strict_blocks.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/blocks/C43.display_blocks.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/blocks/C48.strict_blocks.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/blocks/C48.display_blocks.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/blocks/block_summary.tsv`

**Step 1: Write the block derivation script**

The script must create two outputs:
1. `strict_blocks`
   - higher confidence
   - longer runs
   - stronger neighborhood agreement
2. `display_blocks`
   - lower threshold than strict
   - still filtered for obviously spurious single-gene jumps

Each block row must contain:
```text
sample
sample_scaffold
sample_start
sample_end
parent_group
parent_scaffold
parent_start
parent_end
n_genes
support_score
block_class
```

**Step 2: Run block derivation**

Run:
```bash
python3 scripts/derive_heavy_macrosynteny_blocks.py --sample C43
python3 scripts/derive_heavy_macrosynteny_blocks.py --sample C48
```

Expected: four block tables plus summary.

**Step 3: Verify density**

Run:
```bash
python3 - <<'PY'
import csv
for sample in ['C43','C48']:
    for cls in ['strict','display']:
        path=f'output/analysis/c43_c48/09_heavy_macrosynteny/blocks/{sample}.{cls}_blocks.tsv'
        with open(path) as f:
            rows=list(csv.DictReader(f, delimiter='\\t'))
        print(sample, cls, len(rows))
PY
```

Expected: `display` blocks noticeably denser than `strict`.

### Task 5: Rebuild Panel B Renderer for Heavy Macrosynteny

**Files:**
- Create: `scripts/render_heavy_macrosynteny_panel_B.R`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/figures/panel_B_C43_heavy.png`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/figures/panel_B_C43_heavy.pdf`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/figures/panel_B_C43_heavy.svg`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/figures/panel_B_C48_heavy.png`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/figures/panel_B_C48_heavy.pdf`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/figures/panel_B_C48_heavy.svg`

**Step 1: Write a new renderer instead of mutating the legacy one**

The new renderer must:
1. use `display_blocks`,
2. draw parent scaffolds on the top half,
3. draw hybrid blocks as many bottom-half segments,
4. add a fine assignment-density track,
5. keep minimal labels,
6. export `png/pdf/svg`.

**Step 2: Render C43 and C48**

Run:
```bash
Rscript scripts/render_heavy_macrosynteny_panel_B.R C43
Rscript scripts/render_heavy_macrosynteny_panel_B.R C48
```

Expected: six figure files created.

**Step 3: Visual verification**

Run:
```bash
python3 - <<'PY'
from pathlib import Path
for p in sorted(Path('output/analysis/c43_c48/09_heavy_macrosynteny/figures').glob('panel_B_*_heavy.png')):
    print(p, p.stat().st_size)
PY
```

Expected: non-trivial file sizes and successful image rendering.

### Task 6: Produce Technical Tables for Auditability

**Files:**
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/blocks/C43.heavy_block_audit.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/blocks/C48.heavy_block_audit.tsv`
- Create: `output/analysis/c43_c48/09_heavy_macrosynteny/orthology/heavy_assignment_audit.tsv`

**Step 1: Write audit export logic**

Add code to emit:
1. per-block support summaries,
2. parent assignment confidence summaries,
3. block inclusion reason (`strict`, `display`, `excluded`).

**Step 2: Run audit export**

Run the relevant script(s) again.

Expected: audit TSVs created.

**Step 3: Verify audit rows**

Run:
```bash
wc -l output/analysis/c43_c48/09_heavy_macrosynteny/blocks/*.tsv output/analysis/c43_c48/09_heavy_macrosynteny/orthology/*.tsv
```

Expected: all files non-empty.

### Task 7: Replace Report Figures Only After Visual Approval

**Files:**
- Modify: `output/doc/A.latus_C43_C48重点分析_客户版.docx`
- Modify: `output/doc/A.latus_C43_C48重点分析_技术附件.docx`

**Step 1: Confirm final heavy panel PNGs are the selected version**

Use the heavy figure outputs from Task 5, not any legacy dense/simplified file.

**Step 2: Replace panel B images in both docs**

Update the figure insertions and captions to state this is a macrosynteny-based parental block figure.

**Step 3: Verify document structure**

Run:
```bash
python3 - <<'PY'
from docx import Document
for path in ['output/doc/A.latus_C43_C48重点分析_客户版.docx','output/doc/A.latus_C43_C48重点分析_技术附件.docx']:
    doc=Document(path)
    print(path, len(doc.paragraphs), len(doc.tables), len(doc.inline_shapes))
PY
```

Expected: docs readable and images embedded.

### Task 8: Final Verification and Delivery Bundle

**Files:**
- Create: `output/delivery/A.latus_heavy_macrosynteny_bundle.zip`

**Step 1: Verify heavy outputs exist**

Run:
```bash
find output/analysis/c43_c48/09_heavy_macrosynteny -type f | sort
```

Expected: annotations, orthology, blocks, figures all present.

**Step 2: Create delivery zip**

Run:
```bash
zip -r output/delivery/A.latus_heavy_macrosynteny_bundle.zip \
  output/analysis/c43_c48/09_heavy_macrosynteny \
  output/doc/A.latus_C43_C48重点分析_客户版.docx \
  output/doc/A.latus_C43_C48重点分析_技术附件.docx
```

Expected: zip created successfully.

**Step 3: Manual result summary**

Prepare a concise summary covering:
1. what changed from the legacy simplified panel B,
2. how heavy parent assignment differs from RBH,
3. which files are final customer-facing figures.

Because this workspace is not a git repository, skip commit steps and record that explicitly in the final note.
