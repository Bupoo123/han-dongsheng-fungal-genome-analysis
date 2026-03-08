# C43 C48 Phylogeny Replica Design

## Goal

Produce two independent phylogeny figures for C43 and C48 that communicate the same message as Fig. 1C in the reference paper:

- an explanation-first version for clients
- a replica-first version that visually approaches the dense paper-style tree

## Constraints

- Reuse local BUSCO-based tree outputs instead of rerunning full population-scale phylogenomics from scratch.
- Keep the figure message focused on the three nearby groups the client mentioned: `A. spinulosporus`, `A. quadrilineatus`, and `A. nidulans`.
- Highlight `C43` and `C48` clearly.
- Preserve a publication-like vertical tree layout.

## Chosen Approach

Use the highest-ranked parent-supporting BUSCO locus as the main tree template, then render two filtered styles from the same topology:

1. Explanation-first:
   Keep a compact representative set of parent and outgroup genomes so the relationship is readable at first glance.
2. Replica-first:
   Keep the full local reference set so the figure is denser and closer to the paper screenshot.

## Why This Approach

- It matches the paper's hybrid-origin message better than an ANI tree.
- It avoids inventing unsupported topology from unrelated analyses.
- It is feasible with the current workspace outputs and can be delivered quickly.

## Deliverables

- A new script to render both figures from existing BUSCO tree products.
- One explanation-first figure set.
- One replica-first figure set.
- A short notes file recording the source locus and included taxa.
