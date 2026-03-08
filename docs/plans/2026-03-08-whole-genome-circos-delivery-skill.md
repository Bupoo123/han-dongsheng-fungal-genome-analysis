# Whole-Genome Circos Delivery Skill Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Create a reusable local skill for the current whole-genome circos delivery workflow and push the current git project to GitHub account `bupoo123`.

**Architecture:** Add a local skill under `~/.codex/skills/whole-genome-circos-delivery/` that documents the fixed C43/C44/C48 workflow while clearly marking the small set of files to change when adapting to future microbes. Keep the skill lightweight: one `SKILL.md`, one `agents/openai.yaml`, and an optional thin launcher script that starts the local editor.

**Tech Stack:** Markdown skill docs, shell launcher, existing Python editor, Git, GitHub CLI

---

### Task 1: Create the skill scaffold

**Files:**
- Create: `/Users/bupoo/.codex/skills/whole-genome-circos-delivery/SKILL.md`
- Create: `/Users/bupoo/.codex/skills/whole-genome-circos-delivery/agents/openai.yaml`
- Create: `/Users/bupoo/.codex/skills/whole-genome-circos-delivery/scripts/launch_editor.sh`

**Step 1: Write the failing check**

Run: `test -f /Users/bupoo/.codex/skills/whole-genome-circos-delivery/SKILL.md`
Expected: FAIL because the skill does not exist yet.

**Step 2: Implement the minimal scaffold**

Create:
- a trigger-focused `SKILL.md`
- UI metadata in `agents/openai.yaml`
- a thin launcher script for the current local editor

**Step 3: Verify**

Run: `find /Users/bupoo/.codex/skills/whole-genome-circos-delivery -maxdepth 3 -type f | sort`
Expected: shows the three created files.

### Task 2: Validate the skill content against the current workflow

**Files:**
- Modify: `/Users/bupoo/.codex/skills/whole-genome-circos-delivery/SKILL.md`

**Step 1: Write the failing check**

Run: `rg -n "C43|C44|C48|sample_registry.py|run_whole_genome_circos_editor.py" /Users/bupoo/.codex/skills/whole-genome-circos-delivery/SKILL.md`
Expected: FAIL until the skill references the concrete current workflow and future adaptation points.

**Step 2: Implement**

Document:
- when to use the skill
- current supported workflow
- exact commands and paths
- future generalization points for other microbes

**Step 3: Verify**

Run: `rg -n "C43|C44|C48|sample_registry.py|run_whole_genome_circos_editor.py" /Users/bupoo/.codex/skills/whole-genome-circos-delivery/SKILL.md`
Expected: required anchors are present.

### Task 3: Push the current project to GitHub

**Files:**
- Modify: repository git metadata and remote state

**Step 1: Write the failing check**

Run: `git -C /Users/bupoo/Github/知识库/韩东升项目 remote -v`
Expected: either missing `origin` or not pointing at the final GitHub repository.

**Step 2: Implement**

Use the existing `github-bupoo123` push workflow with an explicit repository name and commit message.

**Step 3: Verify**

Run: `git -C /Users/bupoo/Github/知识库/韩东升项目 remote -v && git -C /Users/bupoo/Github/知识库/韩东升项目 status --short`
Expected: `origin` points to `github.com/bupoo123/...` and working tree is clean after push.
