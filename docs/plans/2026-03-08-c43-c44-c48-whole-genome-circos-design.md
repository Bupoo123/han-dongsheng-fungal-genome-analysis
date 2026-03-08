# C43 C44 C48 Whole-Genome Circos Design

## Goal

Generate three client-facing whole-genome circular summary plots for `C43`, `C44`, and `C48`, each showing:

- outer ideogram of retained scaffolds/contigs
- `gene density` as a blue histogram track
- `GC content` as a green line track

The visual target is the customer-provided example rather than the previously built parental synteny panel B.

## Inputs

- `C43` assembly: `/Users/bupoo/Github/知识库/韩东升项目/Asper-25KF40真菌全基因组结果/1.组装fasta文件/Asper-C43_raw.fa`
- `C44` assembly: `/Users/bupoo/Github/知识库/韩东升项目/Asper-25KF40真菌全基因组结果/1.组装fasta文件/Asper-C44_raw.fa`
- `C48` assembly: `/Users/bupoo/Github/知识库/韩东升项目/25KF40-03-浙一1株真菌全基因组测序报告交付/ASPER_C48_raw.fa`
- `C43` normalized annotation: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations/C43.norm.gff3`
- `C48` normalized annotation: `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/c43_c48/08_synteny_parental/annotations/C48.norm.gff3`
- `C44` annotation: to be generated with the same draft-annotation route used for the existing sample annotations, then normalized to the same feature conventions

## Data Rules

- Use a fixed `10 kb` window for both `gene density` and `GC content`.
- Retain scaffolds/contigs `>=100 kb` for plotting.
- Keep one figure per sample.
- Use the same track order, colors, and scaling logic for all three samples.
- `gene density` is calculated from normalized gene features in `gff3`.
- `GC content` is calculated directly from assembly sequence windows.

## Approach Options Considered

### Option A: One reusable pipeline for annotation + window stats + plot rendering

Pros:
- reproducible for all three samples
- easiest to revise thresholds and rerender later
- keeps intermediate tables for QA and reporting

Cons:
- requires a small amount of new code

Recommendation: use this option.

### Option B: Manual one-off plotting in R for each sample

Pros:
- quick for a single plot if all inputs are already ready

Cons:
- brittle for reruns
- harder to keep `C43/C44/C48` perfectly consistent

### Option C: Only plot top scaffolds without a reusable stats pipeline

Pros:
- fastest first draft

Cons:
- weak audit trail
- harder to defend if the customer asks for adjustments

## Implementation Shape

1. Reuse the existing sample annotation route to produce draft `C44` annotation.
2. Normalize `C44` annotation into the same schema as `C43.norm.gff3` and `C48.norm.gff3`.
3. Build one script that:
   - reads assembly fasta
   - reads normalized `gff3`
   - filters retained contigs by minimum length
   - computes `10 kb` window tables for gene count and GC fraction
   - renders a circular plot that matches the client example closely
4. Run the script for `C43`, `C44`, and `C48`.
5. Save figures and window tables under a dedicated output directory.

## Output Layout

- `/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/`
- `annotations/C44.pred.gff3`
- `annotations/C44.norm.gff3`
- `tracks/C43.windows.tsv`
- `tracks/C44.windows.tsv`
- `tracks/C48.windows.tsv`
- `figures/C43_whole_genome_circos.png`
- `figures/C44_whole_genome_circos.png`
- `figures/C48_whole_genome_circos.png`

## Validation

- Confirm `C44.norm.gff3` contains gene features on retained contigs.
- Confirm each track table contains both `gene_density` and `gc_fraction`.
- Confirm each figure renders with:
  - labeled outer contigs
  - blue histogram gene-density track
  - green GC-content line track
- Spot-check that all three samples use the same window size and contig filter threshold.

## Risks

- `C44` draft annotation quality may be rough; the output is suitable for density visualization, not final annotation claims.
- If the assembly is highly fragmented, even the `>=100 kb` threshold may still yield a busy ideogram. The first fallback is to raise the threshold slightly, but only if needed.
