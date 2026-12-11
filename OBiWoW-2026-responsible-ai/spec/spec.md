# Shared analysis specification

## Scope

This repository contains shared Python code for loading filtered GWAS summary statistics and producing reusable comparison plots.

## Current shared analysis

The shared analysis code shall:

1. Load GWAS summary statistics from gzipped TSV files under `data/gwas/`.
2. Harmonize the available GWAS schemas into a common in-memory representation with at least:
   - trait label
   - chromosome
   - base-pair position
   - p-value
   - variant identifier when available
3. Support chromosome filtering, including whole-genome plots and single-chromosome plots.
4. Compute plotting coordinates suitable for Manhattan-style and Miami-style visualizations.
5. Render a Miami plot comparing two GWAS datasets, with one trait shown above zero and the other mirrored below zero.
6. Support optional sliding-window summary lines for exploratory Miami-style visualizations.
7. Support lightweight reference-build plausibility checks against local reference FASTA files.
8. Support coordinate harmonization via liftover when chain files and an external liftover executable are available.
9. Save figures and related outputs to task-specific output folders.

## Assumptions and constraints

- Input files are filtered GWAS summary statistics from the NHGRI-EBI GWAS Catalog and are not assumed to have identical schemas.
- Chromosomes should be normalized to numeric values where possible; non-standard labels may be excluded unless explicitly supported.
- P-values must be positive and finite to be plotted.
- Build harmonization is not assumed to be unnecessary; studies may arrive on different reference builds and may need explicit conversion before positional comparison.
- Liftover-based harmonization is a practical approximation and may drop or alter rows that do not map cleanly.
- The plotting implementation should rely on Python libraries already available in the repository environment, especially `pandas`, `numpy`, and `matplotlib`.

## Required outputs for task 2

Task 2 shall generate:

1. Legacy exploratory Miami plots for all chromosomes and chromosome 19 using the source coordinates as provided.
2. Harmonized Miami plots for all chromosomes and chromosome 19 after lifting CAS to hg38 for comparison with IHD.
3. At least one diagnostic zoom/comparison figure illustrating the effect of harmonization on chromosome 19 coordinates.
4. Exploratory supplementary outputs documenting sliding-window summaries and build plausibility checks.

These outputs shall be saved under `task2/`.

## Quality requirements

- Shared code must live under `code/`.
- Tests for shared logic must live under `tests/`.
- The code should be reusable for future tasks with different GWAS files and chromosome subsets.