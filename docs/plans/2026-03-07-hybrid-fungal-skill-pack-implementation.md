# Hybrid Fungal Skill Pack Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Build a reusable four-skill package for hybrid fungal genome analysis, parental macrosynteny panel-B rendering, and client-ready docx reporting.

**Architecture:** Use one orchestration skill plus three task-specific skills. Keep `SKILL.md` files lean, move detailed workflow rules into `references/`, and bundle deterministic reusable scripts in `scripts/`.

**Tech Stack:** Markdown, YAML, Python, R, local Codex skill structure under `~/.codex/skills/`.

---

### Task 1: Create the four skill directories

**Files:**
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-analysis-pack/`
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-genome-comparison/`
- Create: `/Users/bupoo/.codex/skills/parental-macrosynteny-circos/`
- Create: `/Users/bupoo/.codex/skills/client-ready-genome-report-docx/`

**Step 1: Create skill roots and standard subdirectories**

Run:
```bash
mkdir -p /Users/bupoo/.codex/skills/{hybrid-fungal-analysis-pack,hybrid-fungal-genome-comparison,parental-macrosynteny-circos,client-ready-genome-report-docx}/{agents,references,scripts}
```

**Step 2: Verify layout exists**

Run:
```bash
find /Users/bupoo/.codex/skills/{hybrid-fungal-analysis-pack,hybrid-fungal-genome-comparison,parental-macrosynteny-circos,client-ready-genome-report-docx} -maxdepth 2 -type d | sort
```
Expected: all four roots plus `agents`, `references`, `scripts`

### Task 2: Write the orchestration skill

**Files:**
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-analysis-pack/SKILL.md`
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-analysis-pack/agents/openai.yaml`
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-analysis-pack/references/routing.md`

**Step 1: Write SKILL.md**
Include:
- trigger conditions only in frontmatter description
- routing logic for full analysis vs panel B vs docx only
- explicit references to the three child skills

**Step 2: Write references/routing.md**
Include:
- decision table
- examples of user prompts and which child skill to use
- note that this skill does not directly run analysis scripts

**Step 3: Write agents/openai.yaml**
Include:
- `display_name`
- `short_description`
- `default_prompt`

### Task 3: Write the main hybrid analysis skill

**Files:**
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-genome-comparison/SKILL.md`
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-genome-comparison/agents/openai.yaml`
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-genome-comparison/references/workflow.md`
- Create: `/Users/bupoo/.codex/skills/hybrid-fungal-genome-comparison/references/io-contract.md`

**Step 1: Write SKILL.md**
Include:
- when to use
- workflow summary: sample choice, BUSCO tree, hotspot screening, panel B prerequisites, deliverables
- when to hand off panel B work to `parental-macrosynteny-circos`
- when to hand off reporting to `client-ready-genome-report-docx`

**Step 2: Write workflow.md**
Include:
- C43/C44 representative selection logic
- BUSCO parental-tree interpretation logic
- `FKS1/CYP51A` result wording constraints

**Step 3: Write io-contract.md**
Include:
- expected input files
- expected output directories
- naming conventions for sample IDs, trees, tables, docx outputs

### Task 4: Write the parental macrosynteny skill

**Files:**
- Create: `/Users/bupoo/.codex/skills/parental-macrosynteny-circos/SKILL.md`
- Create: `/Users/bupoo/.codex/skills/parental-macrosynteny-circos/agents/openai.yaml`
- Create: `/Users/bupoo/.codex/skills/parental-macrosynteny-circos/references/method.md`
- Create: `/Users/bupoo/.codex/skills/parental-macrosynteny-circos/references/io-contract.md`
- Copy/curate scripts into `/Users/bupoo/.codex/skills/parental-macrosynteny-circos/scripts/`

**Step 1: Write SKILL.md**
Include:
- trigger conditions around panel B/macrosynteny/circos
- distinction between strict blocks and display blocks
- caution that BUSCO chord is not equivalent to panel B

**Step 2: Write method.md**
Include:
- annotation manifest
- parent assignment
- strict vs display block derivation
- rendering outputs and what they mean for customers

**Step 3: Copy reusable scripts**
Copy only the scripts needed for this skill:
- `build_heavy_annotation_manifest.py`
- `build_heavy_parent_assignment.py`
- `derive_heavy_macrosynteny_blocks.py`
- `render_heavy_macrosynteny_panel_B.R`
- `export_heavy_macrosynteny_audit.py`

**Step 4: Write io-contract.md**
Include exact input/output file expectations for the heavy panel-B pipeline.

### Task 5: Write the report-generation skill

**Files:**
- Create: `/Users/bupoo/.codex/skills/client-ready-genome-report-docx/SKILL.md`
- Create: `/Users/bupoo/.codex/skills/client-ready-genome-report-docx/agents/openai.yaml`
- Create: `/Users/bupoo/.codex/skills/client-ready-genome-report-docx/references/report-structure.md`
- Create: `/Users/bupoo/.codex/skills/client-ready-genome-report-docx/references/wording-rules.md`
- Copy/curate scripts into `/Users/bupoo/.codex/skills/client-ready-genome-report-docx/scripts/`

**Step 1: Write SKILL.md**
Include:
- when to use
- distinction between customer doc, technical appendix, and method note
- requirement to preserve customer-facing language

**Step 2: Write report-structure.md**
Include:
- expected chapter order
- which analysis artifacts feed which sections
- figure/table naming conventions

**Step 3: Write wording-rules.md**
Include:
- prohibited over-claims
- wording for hotspot detected/not detected
- wording for hybrid-parent evidence

**Step 4: Copy reusable scripts**
Copy only scripts directly relevant to report generation, especially:
- `generate_c43_c48_report.py`

### Task 6: Add agent metadata for all skills

**Files:**
- Modify/Create all `agents/openai.yaml`

**Step 1: Ensure each skill has UI metadata**
Each file should include consistent:
- `display_name`
- `short_description`
- `default_prompt`

**Step 2: Validate wording matches SKILL.md boundaries**
The metadata should not promise workflows not described in the skill body.

### Task 7: Validate the skill package

**Files:**
- Inspect all four skill directories

**Step 1: Validate frontmatter exists in all SKILL.md files**
Run:
```bash
for f in /Users/bupoo/.codex/skills/{hybrid-fungal-analysis-pack,hybrid-fungal-genome-comparison,parental-macrosynteny-circos,client-ready-genome-report-docx}/SKILL.md; do echo "== $f =="; sed -n '1,8p' "$f"; done
```
Expected: valid `name` and `description`

**Step 2: Validate required files exist**
Run:
```bash
find /Users/bupoo/.codex/skills/{hybrid-fungal-analysis-pack,hybrid-fungal-genome-comparison,parental-macrosynteny-circos,client-ready-genome-report-docx} -maxdepth 2 -type f | sort
```
Expected: `SKILL.md`, `agents/openai.yaml`, references, and scripts where applicable

**Step 3: Check for obvious duplication bloat**
Inspect SKILL.md lengths and move any oversized method detail into `references/`.

### Task 8: Summarize usage guidance

**Files:**
- None required beyond final summary

**Step 1: Provide the user with the final package map**
Include:
- what each skill is for
- which one to invoke for common requests
- what scripts were bundled

**Step 2: Note limitations**
Include:
- this package encodes the current `A. latus`-style workflow
- future non-hybrid fungal projects may need separate routing
