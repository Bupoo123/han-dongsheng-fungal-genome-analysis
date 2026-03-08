# C43 C48 Phylogeny Replica Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Build two BUSCO-based phylogeny figures for C43/C48 that prioritize either client readability or paper-style replication.

**Architecture:** Read the ranked BUSCO locus table, pick the top supported locus, load its Newick tree and label map, then render two variants from one source tree by filtering taxa and applying paper-inspired styling. Keep helper functions pure so they can be tested without running rendering.

**Tech Stack:** Python 3, pandas, ete3, pytest, Pillow

---

### Task 1: Add a failing test for taxonomy selection

**Files:**
- Create: `tests/test_make_busco_reference_phylogeny.py`
- Create: `scripts/make_busco_reference_phylogeny.py`

**Step 1: Write the failing test**

Create a test that imports the new script module and asserts:
- explanation mode keeps `C43`, `C48`, one `A. spinulosporus`, one `A. quadrilineatus`, and one `A. nidulans` representative
- replica mode keeps all taxa from the BUSCO reference table
- display labels are converted into readable paper-style names

**Step 2: Run test to verify it fails**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_make_busco_reference_phylogeny.py -q`

Expected: FAIL because the module or helper functions do not exist yet.

### Task 2: Implement the minimal tree selection helpers

**Files:**
- Modify: `scripts/make_busco_reference_phylogeny.py`
- Test: `tests/test_make_busco_reference_phylogeny.py`

**Step 1: Write minimal implementation**

Add pure helpers to:
- read ranked BUSCO locus metadata
- choose the top supported locus
- map taxon labels to readable names and colors
- choose taxon subsets for `explain` and `replica`

**Step 2: Run test to verify it passes**

Run: `pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_make_busco_reference_phylogeny.py -q`

Expected: PASS

### Task 3: Implement tree rendering

**Files:**
- Modify: `scripts/make_busco_reference_phylogeny.py`

**Step 1: Add rendering code**

Render two output variants from the top locus tree:
- `explain`: fewer taxa, wider text spacing, stronger group labels
- `replica`: denser taxon set, more compressed paper-like layout

Write PNG, PDF, SVG, and a notes file describing the chosen locus and taxa.

**Step 2: Run the renderer**

Run:

```bash
python3 /Users/bupoo/Github/知识库/韩东升项目/scripts/make_busco_reference_phylogeny.py \
  --analysis-dir /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48 \
  --outdir /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/04_figures/phylo_replica
```

Expected: both variants render successfully.

### Task 4: Verify rendered figures

**Files:**
- Output: `output/analysis/c43_c48/04_figures/phylo_replica/*`

**Step 1: Render quicklook PNGs if needed**

Inspect the generated PNGs and confirm:
- `C43` and `C48` are obvious
- the three reference species are visually separated
- the replica version is denser than the explanation version

**Step 2: Record notes**

Write a short notes file with:
- source locus
- support score
- explanation-mode taxa
- replica-mode taxa

### Task 5: Final verification

**Files:**
- Modify: none if output is correct

**Step 1: Re-run tests**

Run:

```bash
pytest /Users/bupoo/Github/知识库/韩东升项目/tests/test_make_busco_reference_phylogeny.py -q
```

**Step 2: Re-run renderer**

Run the final render command again to ensure outputs are current.

**Step 3: Commit**

Not applicable unless this workspace is attached to a git repository.
