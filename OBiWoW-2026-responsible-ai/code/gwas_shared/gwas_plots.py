from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Iterable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import subprocess


DEFAULT_CHROMOSOME_COLORS = ("#4C78A8", "#A0CBE8")
GENOME_WIDE_SIGNIFICANCE = -np.log10(5e-8)


@dataclass(frozen=True)
class PlotDataset:
    """Container for one harmonized GWAS dataset and its display label."""

    trait: str
    data: pd.DataFrame


@dataclass(frozen=True)
class ReferenceMatchSummary:
    """Summary of allele agreement between GWAS rows and a reference sequence."""

    total_rows: int
    exact_effect_matches: int
    exact_other_matches: int
    allele_pair_matches: int
    complement_pair_matches: int
    either_pair_matches: int


def _normalize_chromosome(value: object) -> int | None:
    """Convert a chromosome label to an integer code.

    The function accepts common GWAS chromosome formats such as `1`, `chr19`,
    and `X`. Non-standard values that cannot be interpreted are returned as
    `None` so the caller can drop them during data cleaning.
    """

    if pd.isna(value):
        return None
    text = str(value).strip().upper()
    if text.startswith("CHR"):
        text = text[3:]
    mapping = {"X": 23, "Y": 24, "MT": 25, "M": 25}
    if text in mapping:
        return mapping[text]
    try:
        return int(float(text))
    except ValueError:
        return None


def load_gwas_summary(path: str | Path, trait: str) -> PlotDataset:
    """Load a gzipped GWAS summary-statistics file into a common schema.

    The source files for CAS and IHD use different column names for variant
    identifiers, but both provide chromosome, base-pair position, and p-value.
    This function harmonizes those inputs into a small plotting-oriented table
    and precomputes `-log10(p)` for downstream plotting.
    """

    path = Path(path)
    df = pd.read_csv(path, sep="\t", compression="gzip")

    if "variant_id" in df.columns:
        variant_column = "variant_id"
    elif "ID" in df.columns:
        variant_column = "ID"
    else:
        variant_column = None

    harmonized = pd.DataFrame(
        {
            "trait": trait,
            "chromosome": df["chromosome"].map(_normalize_chromosome),
            "position": pd.to_numeric(df["base_pair_location"], errors="coerce"),
            "p_value": pd.to_numeric(df["p_value"], errors="coerce"),
            "variant_id": df[variant_column] if variant_column else pd.Series([pd.NA] * len(df)),
        }
    )

    harmonized = harmonized.dropna(subset=["chromosome", "position", "p_value"]).copy()
    harmonized = harmonized[harmonized["p_value"] > 0].copy()
    harmonized = harmonized[np.isfinite(harmonized["p_value"])].copy()
    harmonized["chromosome"] = harmonized["chromosome"].astype(int)
    harmonized["position"] = harmonized["position"].astype(int)
    harmonized["minus_log10_p"] = -np.log10(harmonized["p_value"])
    harmonized = harmonized.sort_values(["chromosome", "position"], kind="mergesort").reset_index(drop=True)
    return PlotDataset(trait=trait, data=harmonized)


def subset_to_chromosomes(dataset: PlotDataset, chromosomes: Iterable[int]) -> PlotDataset:
    """Return a copy of a dataset restricted to the requested chromosomes."""

    chromosome_set = set(chromosomes)
    filtered = dataset.data[dataset.data["chromosome"].isin(chromosome_set)].copy()
    return PlotDataset(trait=dataset.trait, data=filtered.reset_index(drop=True))


def compute_genomic_x_positions(data: pd.DataFrame, chromosome_order: list[int] | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute cumulative x positions for Manhattan- or Miami-style plots.

    Variants are laid out chromosome by chromosome along one continuous x-axis.
    The returned tuple contains a copy of the input data with an added `x`
    column and a small table of chromosome centers for x-axis tick placement.
    """

    if chromosome_order is None:
        chromosome_order = sorted(data["chromosome"].dropna().unique().tolist())

    max_positions = (
        data.groupby("chromosome", as_index=True)["position"].max().reindex(chromosome_order).fillna(0).astype(int)
    )

    offsets: dict[int, int] = {}
    centers: list[dict[str, float]] = []
    running = 0
    for chrom in chromosome_order:
        offsets[chrom] = running
        chrom_max = int(max_positions.loc[chrom]) if chrom in max_positions.index else 0
        centers.append({"chromosome": chrom, "center": running + chrom_max / 2})
        running += chrom_max

    plotted = data.copy()
    plotted["x"] = plotted["chromosome"].map(offsets) + plotted["position"]
    centers_df = pd.DataFrame(centers)
    return plotted, centers_df


def compute_sliding_window_summary(
    data: pd.DataFrame,
    window_size: int,
    step_size: int,
    summary: str = "max",
) -> pd.DataFrame:
    """Summarize `-log10(p)` in sliding windows along each chromosome.

    Parameters
    ----------
    data:
        Harmonized GWAS data containing at least `chromosome`, `position`, and
        `minus_log10_p`.
    window_size:
        Window width in base pairs.
    step_size:
        Distance in base pairs between consecutive window starts.
    summary:
        Summary statistic to compute inside each window. Currently supports
        `"max"` and `"mean"`.
    """

    if window_size <= 0 or step_size <= 0:
        raise ValueError("window_size and step_size must be positive integers.")
    if summary not in {"max", "mean"}:
        raise ValueError("summary must be either 'max' or 'mean'.")

    rows: list[dict[str, float | int]] = []
    for chrom, chrom_df in data.groupby("chromosome", sort=True):
        chrom_df = chrom_df.sort_values("position")
        max_position = int(chrom_df["position"].max())
        for start in range(0, max_position + 1, step_size):
            end = start + window_size
            window = chrom_df[(chrom_df["position"] >= start) & (chrom_df["position"] < end)]
            if window.empty:
                continue
            if summary == "max":
                score = float(window["minus_log10_p"].max())
            else:
                score = float(window["minus_log10_p"].mean())
            rows.append(
                {
                    "chromosome": int(chrom),
                    "window_start": int(start),
                    "window_end": int(end),
                    "window_midpoint": int(start + window_size / 2),
                    "score": score,
                }
            )

    return pd.DataFrame(rows)


def create_miami_plot(
    top: PlotDataset,
    bottom: PlotDataset,
    output_path: str | Path,
    chromosome: int | None = None,
    title: str | None = None,
    point_size: float = 4.0,
    top_line: pd.DataFrame | None = None,
    bottom_line: pd.DataFrame | None = None,
    top_labels: pd.DataFrame | None = None,
    bottom_labels: pd.DataFrame | None = None,
) -> Path:
    """Create and save a Miami plot comparing two harmonized GWAS datasets.

    The `top` dataset is plotted as positive `-log10(p)` values, while the
    `bottom` dataset is mirrored below zero. When `chromosome` is provided,
    both datasets are filtered before plotting.
    """

    if chromosome is not None:
        top = subset_to_chromosomes(top, [chromosome])
        bottom = subset_to_chromosomes(bottom, [chromosome])

    chromosomes = sorted(set(top.data["chromosome"]).union(set(bottom.data["chromosome"])))
    if not chromosomes:
        raise ValueError("No data available for the requested chromosome selection.")

    combined = pd.concat([top.data[["chromosome", "position"]], bottom.data[["chromosome", "position"]]], ignore_index=True)
    _, centers = compute_genomic_x_positions(combined, chromosome_order=chromosomes)
    top_plot, _ = compute_genomic_x_positions(top.data, chromosome_order=chromosomes)
    bottom_plot, _ = compute_genomic_x_positions(bottom.data, chromosome_order=chromosomes)
    bottom_plot = bottom_plot.copy()
    bottom_plot["minus_log10_p"] = -bottom_plot["minus_log10_p"]

    top_line_plot = None
    bottom_line_plot = None
    if top_line is not None and not top_line.empty:
        top_line_for_x = top_line.rename(columns={"window_midpoint": "position"})
        top_line_plot, _ = compute_genomic_x_positions(top_line_for_x, chromosome_order=chromosomes)
    if bottom_line is not None and not bottom_line.empty:
        bottom_line_for_x = bottom_line.rename(columns={"window_midpoint": "position"})
        bottom_line_plot, _ = compute_genomic_x_positions(bottom_line_for_x, chromosome_order=chromosomes)
        bottom_line_plot = bottom_line_plot.copy()
        bottom_line_plot["score"] = -bottom_line_plot["score"]

    top_label_plot = None
    bottom_label_plot = None
    if top_labels is not None and not top_labels.empty:
        top_label_plot, _ = compute_genomic_x_positions(top_labels, chromosome_order=chromosomes)
    if bottom_labels is not None and not bottom_labels.empty:
        bottom_label_plot, _ = compute_genomic_x_positions(bottom_labels, chromosome_order=chromosomes)
        bottom_label_plot = bottom_label_plot.copy()
        bottom_label_plot["minus_log10_p"] = -bottom_label_plot["minus_log10_p"]

    fig, ax = plt.subplots(figsize=(16, 8))
    for index, chrom in enumerate(chromosomes):
        color = DEFAULT_CHROMOSOME_COLORS[index % len(DEFAULT_CHROMOSOME_COLORS)]
        top_chr = top_plot[top_plot["chromosome"] == chrom]
        bottom_chr = bottom_plot[bottom_plot["chromosome"] == chrom]
        if not top_chr.empty:
            ax.scatter(top_chr["x"], top_chr["minus_log10_p"], s=point_size, c=color, linewidths=0, rasterized=True)
        if not bottom_chr.empty:
            ax.scatter(bottom_chr["x"], bottom_chr["minus_log10_p"], s=point_size, c=color, linewidths=0, rasterized=True)

    if top_line_plot is not None:
        ax.plot(top_line_plot["x"], top_line_plot["score"], color="#1F2A44", linewidth=1.5)
    if bottom_line_plot is not None:
        ax.plot(bottom_line_plot["x"], bottom_line_plot["score"], color="#7A1F1F", linewidth=1.5)

    if top_label_plot is not None:
        for row in top_label_plot.itertuples(index=False):
            ax.annotate(
                str(row.label),
                xy=(row.x, row.minus_log10_p),
                xytext=(0, 6),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=8,
                color="black",
            )

    if bottom_label_plot is not None:
        for row in bottom_label_plot.itertuples(index=False):
            ax.annotate(
                str(row.label),
                xy=(row.x, row.minus_log10_p),
                xytext=(0, -6),
                textcoords="offset points",
                ha="center",
                va="top",
                fontsize=8,
                color="black",
            )

    ax.axhline(0, color="black", linewidth=0.8)
    ax.axhline(GENOME_WIDE_SIGNIFICANCE, color="grey", linestyle="--", linewidth=0.8)
    ax.axhline(-GENOME_WIDE_SIGNIFICANCE, color="grey", linestyle="--", linewidth=0.8)
    ax.set_xticks(centers["center"])
    ax.set_xticklabels([str(c) for c in centers["chromosome"]])
    ax.set_xlabel("Chromosome")
    ax.set_ylabel(r"$-\log_{10}(p)$")

    max_y = max(
        top_plot["minus_log10_p"].max() if not top_plot.empty else 0,
        (-bottom_plot["minus_log10_p"]).max() if not bottom_plot.empty else 0,
    )
    ax.set_ylim(-(max_y + 1), max_y + 1)
    ax.text(0.01, 0.98, top.trait, transform=ax.transAxes, ha="left", va="top", fontsize=12, fontweight="bold")
    ax.text(0.01, 0.02, bottom.trait, transform=ax.transAxes, ha="left", va="bottom", fontsize=12, fontweight="bold")
    ax.set_title(title or f"Miami plot: {top.trait} vs {bottom.trait}")

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)
    return output_path


def summarize_reference_matches(data: pd.DataFrame, fasta_path: str | Path, chromosome: int = 21) -> ReferenceMatchSummary:
    """Compare GWAS alleles on one chromosome against a local reference FASTA.

    This check is intended as a lightweight clue about which reference build may
    fit a GWAS file better. It only works on rows that contain single-base
    alleles and requires `effect_allele` and `other_allele` columns to still be
    present in `data`.
    """

    import pysam

    complement = str.maketrans({"A": "T", "C": "G", "G": "C", "T": "A"})

    if not {"chromosome", "position", "effect_allele", "other_allele"}.issubset(data.columns):
        raise ValueError("Data must include chromosome, position, effect_allele, and other_allele columns.")

    chrom_data = data[data["chromosome"] == chromosome].copy()
    chrom_data = chrom_data[
        chrom_data["effect_allele"].astype(str).str.len().eq(1)
        & chrom_data["other_allele"].astype(str).str.len().eq(1)
    ].copy()
    chrom_data["effect_allele"] = chrom_data["effect_allele"].astype(str).str.upper()
    chrom_data["other_allele"] = chrom_data["other_allele"].astype(str).str.upper()
    chrom_data = chrom_data[
        chrom_data["effect_allele"].isin(list("ACGT")) & chrom_data["other_allele"].isin(list("ACGT"))
    ].copy()

    fasta = pysam.FastaFile(str(fasta_path))
    ref_name = fasta.references[0]

    exact_effect = 0
    exact_other = 0
    pair_matches = 0
    complement_pair_matches = 0

    for row in chrom_data.itertuples(index=False):
        ref_base = fasta.fetch(ref_name, int(row.position) - 1, int(row.position)).upper()
        if ref_base == row.effect_allele:
            exact_effect += 1
        if ref_base == row.other_allele:
            exact_other += 1
        allele_pair = {row.effect_allele, row.other_allele}
        if ref_base in allele_pair:
            pair_matches += 1
        ref_comp = ref_base.translate(complement)
        if ref_comp in allele_pair:
            complement_pair_matches += 1

    either_pair = pair_matches + complement_pair_matches - sum(
        1
        for row in chrom_data.itertuples(index=False)
        if fasta.fetch(ref_name, int(row.position) - 1, int(row.position)).upper() in {row.effect_allele, row.other_allele}
        and fasta.fetch(ref_name, int(row.position) - 1, int(row.position)).upper().translate(complement) in {row.effect_allele, row.other_allele}
    )

    return ReferenceMatchSummary(
        total_rows=len(chrom_data),
        exact_effect_matches=exact_effect,
        exact_other_matches=exact_other,
        allele_pair_matches=pair_matches,
        complement_pair_matches=complement_pair_matches,
        either_pair_matches=either_pair,
    )


def liftover_positions(
    data: pd.DataFrame,
    chain_path: str | Path,
    chromosome_col: str = "chromosome",
    position_col: str = "position",
) -> pd.DataFrame:
    """Lift genomic coordinates from hg19 to hg38 using UCSC liftOver.

    The input is expected to use 1-based positions. The returned DataFrame is a
    copy of the input with updated `chromosome` and `position` values for rows
    that successfully map. Unmapped rows are dropped.
    """

    chain_path = Path(chain_path)
    work = data.copy().reset_index(drop=False).rename(columns={"index": "original_index"})

    with TemporaryDirectory() as tmpdir:
        tmpdir = Path(tmpdir)
        bed_in = tmpdir / "input.bed"
        bed_out = tmpdir / "mapped.bed"
        unmapped = tmpdir / "unmapped.bed"

        bed_rows = pd.DataFrame(
            {
                "chrom": "chr" + work[chromosome_col].astype(str),
                "start": work[position_col].astype(int) - 1,
                "end": work[position_col].astype(int),
                "name": work["original_index"].astype(str),
            }
        )
        bed_rows.to_csv(bed_in, sep="\t", header=False, index=False)

        subprocess.run(
            ["liftOver", str(bed_in), str(chain_path), str(bed_out), str(unmapped)],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

        mapped = pd.read_csv(
            bed_out,
            sep="\t",
            header=None,
            names=["chrom", "start", "end", "name"],
        )
        mapped["original_index"] = mapped["name"].astype(int)
        mapped[chromosome_col] = mapped["chrom"].str.replace("^chr", "", regex=True)
        mapped[position_col] = mapped["start"].astype(int) + 1

    merged = work.merge(mapped[["original_index", chromosome_col, position_col]], on="original_index", suffixes=("", "_lifted"))
    merged[chromosome_col] = merged[f"{chromosome_col}_lifted"]
    merged[position_col] = merged[f"{position_col}_lifted"]
    mapped_index = merged["original_index"].astype(int).tolist()
    source_cols = [col for col in work.columns if col != "original_index"]
    source_data = work.set_index("original_index").loc[mapped_index, source_cols].reset_index(drop=True)
    for col in source_cols:
        if col not in {chromosome_col, position_col}:
            merged[col] = source_data[col].values
    drop_cols = ["original_index", "chromosome_lifted", "position_lifted", "name", "chrom", "start", "end"]
    existing = [col for col in drop_cols if col in merged.columns]
    merged = merged.drop(columns=existing)
    merged[chromosome_col] = pd.to_numeric(merged[chromosome_col], errors="coerce")
    merged[position_col] = pd.to_numeric(merged[position_col], errors="coerce")
    merged = merged.dropna(subset=[chromosome_col, position_col]).copy()
    merged[chromosome_col] = merged[chromosome_col].astype(int)
    merged[position_col] = merged[position_col].astype(int)
    return merged.reset_index(drop=True)