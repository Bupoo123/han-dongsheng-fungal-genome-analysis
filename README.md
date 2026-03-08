# Han Dongsheng Fungal Genome Analysis

This repository contains the reusable tooling built around the whole-genome circos workflow for the C43, C44, and C48 fungal samples.

## What is included

- `scripts/`
  - data-building scripts for whole-genome circos tracks
- `tools/whole_genome_circos_editor/`
  - local HTML editor for sample switching, theme presets, label/layout tuning, and PNG/SVG export
- `tools/panelb_editor/`
  - related local editor work kept for reference
- `tests/`
  - regression tests for the whole-genome circos pipeline and editor
- `output/analysis/whole_genome_circos/`
  - generated annotations, tracks, figures, and logs used by the editor
- `docs/plans/`
  - design and implementation notes for the workflow

## Run the editor

```bash
python3 tools/whole_genome_circos_editor/run_whole_genome_circos_editor.py
```

Open:

- `http://127.0.0.1:8766`

## Rebuild track tables

```bash
python3 scripts/build_whole_genome_circos_tracks.py --sample C43 --sample C44 --sample C48
```

## Verify

```bash
python3 -m pytest tests/test_whole_genome_circos.py tests/test_whole_genome_circos_editor.py -v
```

## Notes

- This published version intentionally excludes the large raw analysis cache, `tmp/`, and local delivery archives.
- A local Codex skill for this workflow is installed separately at:
  - `~/.codex/skills/whole-genome-circos-delivery/`
