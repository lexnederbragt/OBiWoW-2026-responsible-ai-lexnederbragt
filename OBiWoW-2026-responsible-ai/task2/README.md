# Task 2: Miami plots for CAS and IHD

This folder contains the task 2 deliverables for comparing the GWAS summary statistics in:

- `data/gwas/CAS.tsv.gz`
- `data/gwas/IHD.tsv.gz`

## Outputs

### Legacy plots created before build harmonization

- `miami_all_chromosomes.png`: original Miami plot across all plotted chromosomes, with CAS on top and IHD on the bottom, using the source coordinates as provided.
- `miami_chr19.png`: original chromosome 19 Miami plot using the source coordinates as provided.

These are useful for exploratory viewing, but they compare likely hg19 CAS coordinates against likely hg38 IHD coordinates and therefore should not be treated as build-harmonized positional comparisons.

### Harmonized plots on hg38 coordinates

- `miami_all_chromosomes_harmonized_hg38.png`: Miami plot after lifting CAS from hg19 to hg38 and comparing it with IHD on hg38.
- `miami_chr19_harmonized_hg38.png`: chromosome 19 Miami plot after lifting CAS to hg38.

These are the preferred plots for positional comparison.

### Zoomed comparison showing what went wrong before harmonization

- `zoom_chr19_pre_vs_harmonized_cas.png`: a chromosome 19 comparison figure showing CAS positions before and after liftover, plus the coordinate shifts introduced by harmonization.
- `diagnostic_chr19_liftover_shift_and_region.png`: a more detailed chromosome 19 diagnostic figure combining the largest liftover shifts with a side-by-side pre-vs-post regional comparison.
- `zoom_chr19_40_47mbp_pre_vs_post.png`: a dedicated chromosome 19 zoom plot for the 40-47 Mbp interval, showing CAS before and after liftover plus the corresponding coordinate shifts.

### Additional exploratory outputs

- `miami_all_chromosomes_windowed.png`: exploratory Miami plot across all chromosomes with a sliding-window summary line.
- `miami_chr19_windowed.png`: exploratory chromosome 19 Miami plot with a sliding-window summary line.
- `reference_build_check.md`: exploratory note comparing chromosome 21 GWAS alleles to the local hg19 and hg38 chromosome 21 references.
- `critical_discussion.md`: short discussion note on reference genomes, compatibility and graph-based futures.

## How to regenerate the figures

From the repository root, run:

```bash
python task2/generate_miami_plots.py
python task2/harmonize_and_compare_miami.py
python task2/explore_windowed_miami.py
python task2/check_reference_build.py
```

The shared plotting code used by these scripts lives under `code/gwas_shared/`.

For the exploratory windowed plots, the line shows the **maximum `-log10(p)`** inside a **1 Mb sliding window** with a **250 kb step size**.

The reference-build check uses the local `data/reference/hg19-chr21.fa.gz` and `data/reference/hg38-chr21.fa.gz` files to see which build's chromosome 21 reference base agrees better with the GWAS alleles. This is only a plausibility check, not definitive proof of the original study build.

## Recommended interpretation

If you only want one set of Miami plots to interpret, use the harmonized hg38 outputs:

- `miami_all_chromosomes_harmonized_hg38.png`
- `miami_chr19_harmonized_hg38.png`

Use the original `miami_all_chromosomes.png` and `miami_chr19.png` only as record of the pre-harmonization exploratory step.

## Filtering done before plotting

The plotting code does not apply any new significance threshold beyond what is already present in the source files.
However, it performs a small amount of data cleaning before plotting:

1. The input files are reduced to a harmonized set of plotting columns:
   - trait label
   - chromosome
   - base-pair position
   - p-value
   - variant identifier when available
2. Chromosome labels are normalized to numeric codes where possible.
   - Examples: `1` stays `1`, `chr19` becomes `19`, and `X` becomes `23`.
3. Rows are removed if any of these required fields are missing after parsing:
   - chromosome
   - base-pair position
   - p-value
4. Rows are removed if `p_value <= 0`.
5. Rows are removed if `p_value` is not finite.
6. For the chromosome 19 figure, the cleaned data are additionally restricted to chromosome 19.

## Important context about the source files

According to `data/gwas/README.md`, the source files are already filtered GWAS summary statistics from the GWAS Catalog:

- `CAS.tsv.gz`: filtered to `p-value < 0.05`
- `IHD.tsv.gz`: filtered to `p-value < 0.01`

So the figures visualize already-filtered summary statistics, followed by the minimal technical cleaning steps listed above.