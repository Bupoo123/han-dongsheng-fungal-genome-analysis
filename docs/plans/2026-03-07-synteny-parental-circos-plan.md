# Synteny Parental Circos Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Replace the current BUSCO-based panel B with per-isolate parental-assigned synteny circos figures for `C43` and `C48`, aligned to the logic of Fig. 1B in Steenwyk et al. 2024.

**Architecture:** Build a gene-level parental assignment pipeline first, then collapse consecutive assigned genes into syntenic blocks, then render one circos per isolate (`C43`, `C48`) against the two parental references. Keep the BUSCO tree workflow for panel C; do not mix BUSCO loci into panel B anymore.

**Tech Stack:** `R` (`circlize`, `ggplot2`), `miniprot` or `augustus` for draft gene prediction, `blastn/blastp`, optional `jcvi` or `MCScanX`-style collinearity helpers, shell utilities, Python for TSV normalization.

---

### Task 1: Freeze inputs and reference roles

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/reference_manifest.tsv`
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/docs/plans/2026-03-07-synteny-parental-circos-plan.md`

**Step 1: Write the manifest scaffold**

Create a TSV with columns:
- `role`
- `assembly_accession`
- `label`
- `fasta_path`
- `annotation_path`
- `protein_path`
- `status`

Rows to include:
- `sample`, `C43`, `C43`, `/Users/bupoo/Github/知识库/韩东升项目/Asper-25KF40真菌全基因组结果/1.组装fasta文件/Asper-C43_raw.fa`
- `sample`, `C48`, `C48`, `/Users/bupoo/Github/知识库/韩东升项目/25KF40-03-浙一1株真菌全基因组测序报告交付/ASPER_C48_raw.fa`
- `parent_spin`, `GCA_003574815.1`, `A. spinulosporus NRRL2395T`, `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/00_metadata/references/GCA_003574815.1.fna`
- `parent_quad`, `GCA_013305525.1`, `A. quadrilineatus NRRL201T`, `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/00_metadata/references/GCA_013305525.1.fna`
- `hybrid_control`, `GCA_013305935.1`, `A. latus MO46149`, `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/00_metadata/references/GCA_013305935.1.fna`

**Step 2: Fill known annotation status**

Mark all parent/reference annotations currently missing as `missing_annotation` unless an actual `gff/faa` file exists under `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/00_metadata/references`.

**Step 3: Verify file existence**

Run:
```bash
python3 - <<'PY'
import csv, os
p='/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/reference_manifest.tsv'
with open(p) as f:
    rows=list(csv.DictReader(f, delimiter='\t'))
for r in rows:
    print(r['assembly_accession'], os.path.exists(r['fasta_path']), r['annotation_path'] or '-', r['protein_path'] or '-')
PY
```
Expected: all FASTA paths print `True`; annotations may be empty.

**Step 4: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/reference_manifest.tsv /Users/bupoo/Github/知识库/韩东升项目/docs/plans/2026-03-07-synteny-parental-circos-plan.md
git commit -m "docs: add synteny parental circos input manifest"
```

### Task 2: Decide annotation path and generate draft annotations for C43/C48

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations/C43.pred.gff3`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations/C43.pred.faa`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations/C48.pred.gff3`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations/C48.pred.faa`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/logs/annotation_method.txt`

**Step 1: Choose minimal annotation route**

Use this decision rule:
- If parent proteins become available: prefer `miniprot` liftover from parental proteins to sample genomes.
- If no parent proteins are available: run `BUSCO`/`augustus`-backed draft prediction or `funannotate predict` substitute only for gene coordinates needed for synteny.

**Step 2: Record chosen method**

Write a text file describing:
- tool name
- version
- input FASTA
- evidence source
- known limitation: draft gene models for synteny visualization, not final genome annotation

**Step 3: Run prediction for `C43` and `C48`**

Expected output per sample:
- gene coordinates in GFF3
- protein FASTA
- stable gene IDs containing sample prefix

**Step 4: Verify predicted genes exist**

Run:
```bash
rg -n "\tmRNA\t|\tgene\t" /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations/*.gff3 | sed -n '1,20p'
seqkit stats /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations/*.faa
```
Expected: thousands of genes/proteins, not just target loci.

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/logs/annotation_method.txt
git commit -m "feat: generate draft sample annotations for synteny analysis"
```

### Task 3: Obtain parental annotations or proteins for the two parental references

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/parent_refs/GCA_003574815.1.gff3`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/parent_refs/GCA_003574815.1.faa`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/parent_refs/GCA_013305525.1.gff3`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/parent_refs/GCA_013305525.1.faa`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/logs/parent_reference_fetch.tsv`

**Step 1: Try primary source retrieval**

Fetch official annotation/protein packages for:
- `GCA_003574815.1`
- `GCA_013305525.1`

**Step 2: Fallback if official annotation is absent**

Run the same draft annotation route used for the samples, but keep a note that parental gene models are inferred.

**Step 3: Validate annotation completeness**

Run:
```bash
seqkit stats /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/parent_refs/*.faa
rg -n "\tgene\t|\tmRNA\t" /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/parent_refs/*.gff3 | sed -n '1,20p'
```
Expected: both parent references have usable gene/protein catalogs.

**Step 4: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/parent_refs /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/logs/parent_reference_fetch.tsv
git commit -m "feat: add parental reference annotations for synteny analysis"
```

### Task 4: Build reciprocal-best-hit parental assignment tables

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh/C43_vs_parents_rbbh.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh/C48_vs_parents_rbbh.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh/C43_parent_assignment.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh/C48_parent_assignment.tsv`

**Step 1: Build combined parental database**

Concatenate parent protein or CDS sets into one database with parent-prefixed IDs.

**Step 2: Run reciprocal best hit workflow**

For each sample gene:
- best hit from sample to combined parents
- reciprocal best hit back to sample
- mark assignment as `spin-like`, `quad-like`, `ambiguous`, or `unassigned`

**Step 3: Keep the evidence columns**

Required columns:
- `sample_gene`
- `sample_contig`
- `sample_gene_order`
- `best_parent_gene`
- `best_parent_species`
- `rbh_pass`
- `bitscore`
- `pident`
- `coverage`
- `assigned_parent`

**Step 4: Verify assignment balance and completeness**

Run:
```bash
python3 - <<'PY'
import csv, collections
for p in [
'/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh/C43_parent_assignment.tsv',
'/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh/C48_parent_assignment.tsv']:
    c=collections.Counter()
    with open(p) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            c[r['assigned_parent']]+=1
    print(p, dict(c))
PY
```
Expected: substantial counts for both `spin-like` and `quad-like`; some ambiguous genes are acceptable.

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh
git commit -m "feat: assign sample genes to parental references by reciprocal best hit"
```

### Task 5: Collapse assigned genes into syntenic blocks

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks/C43_syntenic_blocks.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks/C48_syntenic_blocks.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks/C43_scaffolds_gt100kb.tsv`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks/C48_scaffolds_gt100kb.tsv`

**Step 1: Define block rule to match paper logic**

A block must satisfy:
- genes are consecutive on the sample scaffold by gene order
- all genes are robustly assigned to the same parent
- minimum block size `>= 15 genes`
- scaffold length `> 100 kb` for display table

**Step 2: Implement block caller**

Use a small Python or R script to scan ordered assignments and emit blocks with:
- `sample`
- `scaffold`
- `scaffold_length`
- `block_id`
- `start_gene`
- `end_gene`
- `start_pos`
- `end_pos`
- `n_genes`
- `assigned_parent`

**Step 3: Generate block summaries**

Produce counts and lengths per parent for each sample.

**Step 4: Validate block count and continuity**

Run:
```bash
column -ts $'\t' /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks/C43_syntenic_blocks.tsv | sed -n '1,20p'
column -ts $'\t' /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks/C48_syntenic_blocks.tsv | sed -n '1,20p'
```
Expected: multiple long blocks from both parents; if not, revisit annotation quality.

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks
git commit -m "feat: derive parental syntenic blocks for C43 and C48"
```

### Task 6: Render publication-style circos panel B per isolate

**Files:**
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/scripts/make_hybrid_reference_style_panels_R.R`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C43_parental_synteny.png`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C48_parental_synteny.png`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C43_parental_synteny.pdf`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C48_parental_synteny.pdf`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C43_parental_synteny.svg`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C48_parental_synteny.svg`

**Step 1: Replace BUSCO chord logic for panel B**

Panel B should show:
- top/right parental reference arcs (`A. spinulosporus`, `A. quadrilineatus`)
- bottom hybrid scaffold arcs for one isolate only
- ribbons = syntenic blocks, colored by assigned parent
- optional thin inner heat strip for per-gene assignments if data are dense enough

**Step 2: Match paper display rules**

Use only:
- scaffolds `>100 kb`
- blocks with `>=15 genes`

**Step 3: Export one file per isolate**

Required filenames:
- `panel_B_C43_parental_synteny.*`
- `panel_B_C48_parental_synteny.*`

**Step 4: Visual validation**

Check:
- no apparent forced 50:50 symmetry unless data really support it
- parental arcs are visually separate from sample arcs
- labels do not overlap
- ribbons are block-level, not single BUSCO-level

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/scripts/make_hybrid_reference_style_panels_R.R /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C43_parental_synteny.* /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C48_parental_synteny.*
git commit -m "feat: replace BUSCO chord panel with parental synteny circos figures"
```

### Task 7: Update report language and legacy handling

**Files:**
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/output/doc/A.latus_C43_C48重点分析_客户版.docx`
- Modify: `/Users/bupoo/Github/知识库/韩东升项目/output/doc/A.latus_C43_C48重点分析_技术附件.docx`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/legacy_busco_panel_B_notes.txt`

**Step 1: Downgrade old BUSCO-based panel B**

Document that old `panel_B_*_parental_chord` figures are legacy exploratory visualizations, not the final evidence figure.

**Step 2: Replace figure references in both reports**

Use the new synteny panels and update the text to say:
- `B panel is based on parental-assigned syntenic blocks`
- `C panel remains BUSCO/phylogenomic evidence`

**Step 3: Add a methods note**

State clearly that panel B uses:
- draft or official gene annotation
- reciprocal best hit parent assignment
- consecutive same-parent gene blocks
- display thresholds of `>=15 genes` and `>100 kb scaffold`

**Step 4: Verify document rendering**

Use the repo DOCX workflow to re-render and inspect the pages containing panel B.

**Step 5: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/output/doc/A.latus_C43_C48重点分析_客户版.docx /Users/bupoo/Github/知识库/韩东升项目/output/doc/A.latus_C43_C48重点分析_技术附件.docx /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/legacy_busco_panel_B_notes.txt
git commit -m "docs: update reports with parental synteny panel B"
```

### Task 8: Verification and delivery

**Files:**
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/delivery/A.latus_parental_synteny_update_20260307.zip`
- Create: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/verification_summary.md`

**Step 1: Run analysis verification**

Run:
```bash
python3 - <<'PY'
from pathlib import Path
need = [
'/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh/C43_parent_assignment.tsv',
'/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/rbbh/C48_parent_assignment.tsv',
'/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks/C43_syntenic_blocks.tsv',
'/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/blocks/C48_syntenic_blocks.tsv',
'/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C43_parental_synteny.png',
'/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/07_reference_style_panels_R/panel_B_C48_parental_synteny.png']
for p in need:
    print(Path(p).exists(), p)
PY
```
Expected: all `True`.

**Step 2: Render-check figures**

Open the generated PNGs and verify label overlap, ribbon clarity, and color consistency with panel C.

**Step 3: Package delivery zip**

Include:
- new panel B PNG/PDF/SVG
- block TSVs
- parent assignment TSVs
- updated DOCX files

**Step 4: Commit**

```bash
git add /Users/bupoo/Github/知识库/韩东升项目/output/delivery/A.latus_parental_synteny_update_20260307.zip /Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/verification_summary.md
git commit -m "chore: package parental synteny deliverables"
```
