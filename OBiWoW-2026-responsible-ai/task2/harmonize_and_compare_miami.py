from __future__ import annotations

from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "code"))

from gwas_shared.gwas_plots import PlotDataset, create_miami_plot, liftover_positions, load_gwas_summary, subset_to_chromosomes


DATA_DIR = REPO_ROOT / "data" / "gwas"
LIFTOVER_CHAIN = REPO_ROOT / "data" / "liftover" / "hg19ToHg38.over.chain.gz"
TASK_DIR = REPO_ROOT / "task2"


def load_cas_for_liftover() -> pd.DataFrame:
    """Load CAS with the columns needed for harmonized plotting and comparison."""

    df = pd.read_csv(DATA_DIR / "CAS.tsv.gz", sep="\t", compression="gzip")
    df["chromosome"] = pd.to_numeric(df["chromosome"], errors="coerce")
    df["position"] = pd.to_numeric(df["base_pair_location"], errors="coerce")
    df["p_value"] = pd.to_numeric(df["p_value"], errors="coerce")
    df = df.dropna(subset=["chromosome", "position", "p_value"]).copy()
    df = df[df["p_value"] > 0].copy()
    df["chromosome"] = df["chromosome"].astype(int)
    df["position"] = df["position"].astype(int)
    df["minus_log10_p"] = -np.log10(df["p_value"])
    return df


def build_plot_dataset_from_dataframe(df: pd.DataFrame, trait: str) -> PlotDataset:
    """Wrap an already prepared dataframe as a PlotDataset."""

    plot_df = df[["chromosome", "position", "p_value", "minus_log10_p"]].copy()
    plot_df["variant_id"] = df.get("variant_id", pd.Series([pd.NA] * len(df)))
    return PlotDataset(trait=trait, data=plot_df.sort_values(["chromosome", "position"]).reset_index(drop=True))


def make_zoom_comparison_plot(cas_pre: pd.DataFrame, cas_post: pd.DataFrame, output_path: Path) -> None:
    """Create a chr19 zoom plot showing how liftover shifts CAS coordinates."""

    pre19 = cas_pre[cas_pre["chromosome"] == 19].copy()
    post19 = cas_post[cas_post["chromosome"] == 19].copy()
    merged = pre19.merge(
        post19[["variant_id", "position", "minus_log10_p"]],
        on="variant_id",
        suffixes=("_pre", "_post"),
    )
    merged["shift"] = merged["position_post"] - merged["position_pre"]
    focus = merged[merged["shift"] != 0].copy().sort_values("position_pre")
    if focus.empty:
        focus = merged.sort_values("position_pre").head(500)
    else:
        focus = focus.head(500)

    fig, axes = plt.subplots(2, 1, figsize=(14, 8), sharex=False)
    axes[0].scatter(
        focus["position_pre"],
        focus["minus_log10_p_pre"],
        s=18,
        color="#0072B2",
        marker="o",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.9,
        label="Pre-harmonization CAS (hg19 coords, circles)",
    )
    axes[0].scatter(
        focus["position_post"],
        focus["minus_log10_p_post"],
        s=24,
        color="#D55E00",
        marker="^",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.9,
        label="Lifted CAS (hg38 coords, triangles)",
    )
    axes[0].set_ylabel(r"$-\log_{10}(p)$")
    axes[0].set_title("Chromosome 19 zoom: pre-harmonization vs lifted CAS coordinates")
    axes[0].legend(loc="upper right")

    axes[1].scatter(
        focus["position_pre"],
        focus["shift"],
        s=18,
        color="#009E73",
        marker="s",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.85,
        label="Coordinate shift (squares)",
    )
    axes[1].axhline(0, color="black", linewidth=0.8, linestyle="--")
    axes[1].set_xlabel("Original CAS hg19 position")
    axes[1].set_ylabel("hg38 - hg19 position shift")
    axes[1].set_title("Coordinate shifts after liftover on chromosome 19")
    axes[1].legend(loc="upper right")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def make_shift_and_region_comparison_plot(cas_pre: pd.DataFrame, cas_post: pd.DataFrame, output_path: Path) -> None:
    """Create a combined diagnostic plot for large chr19 liftover shifts.

    The top panel highlights the largest coordinate shifts on chromosome 19.
    The bottom row shows the same region before and after harmonization so the
    positional discrepancy is easier to see.
    """

    pre19 = cas_pre[cas_pre["chromosome"] == 19].copy()
    post19 = cas_post[cas_post["chromosome"] == 19].copy()
    merged = pre19.merge(
        post19[["variant_id", "position", "minus_log10_p"]],
        on="variant_id",
        suffixes=("_pre", "_post"),
    )
    merged["shift"] = merged["position_post"] - merged["position_pre"]
    merged["abs_shift"] = merged["shift"].abs()
    largest = merged.sort_values(["abs_shift", "minus_log10_p_pre"], ascending=[False, False]).head(300)

    if largest.empty:
        largest = merged.sort_values("minus_log10_p_pre", ascending=False).head(300)

    center_pre = int(largest["position_pre"].median())
    center_post = int(largest["position_post"].median())
    window = 200_000
    region_pre = pre19[pre19["position"].between(center_pre - window, center_pre + window)].copy()
    region_post = post19[post19["position"].between(center_post - window, center_post + window)].copy()

    fig = plt.figure(figsize=(14, 10))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1])
    ax_top = fig.add_subplot(gs[0, :])
    ax_left = fig.add_subplot(gs[1, 0])
    ax_right = fig.add_subplot(gs[1, 1])

    ax_top.scatter(
        largest["position_pre"],
        largest["shift"],
        s=20,
        color="#009E73",
        marker="s",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.85,
        label="Largest chr19 shifts",
    )
    ax_top.axhline(0, color="black", linewidth=0.8, linestyle="--")
    ax_top.set_title("Largest chromosome 19 coordinate shifts after liftover")
    ax_top.set_xlabel("Original CAS hg19 position")
    ax_top.set_ylabel("hg38 - hg19 position shift")
    ax_top.legend(loc="upper right")

    ax_left.scatter(
        region_pre["position"],
        region_pre["minus_log10_p"],
        s=18,
        color="#0072B2",
        marker="o",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.9,
    )
    ax_left.set_title("Same chr19 region before harmonization (hg19)")
    ax_left.set_xlabel("hg19 position")
    ax_left.set_ylabel(r"$-\log_{10}(p)$")

    ax_right.scatter(
        region_post["position"],
        region_post["minus_log10_p"],
        s=24,
        color="#D55E00",
        marker="^",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.9,
    )
    ax_right.set_title("Corresponding chr19 region after liftover (hg38)")
    ax_right.set_xlabel("hg38 position")
    ax_right.set_ylabel(r"$-\log_{10}(p)$")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def make_requested_chr19_region_plot(cas_pre: pd.DataFrame, cas_post: pd.DataFrame, output_path: Path) -> None:
    """Create the requested chr19 40-47 Mbp pre-vs-post comparison plot."""

    start = 40_000_000
    end = 47_000_000
    pre19 = cas_pre[(cas_pre["chromosome"] == 19) & (cas_pre["position"].between(start, end))].copy()
    post19 = cas_post[(cas_post["chromosome"] == 19) & (cas_post["position"].between(start, end))].copy()
    merged = pre19.merge(
        post19[["variant_id", "position"]],
        on="variant_id",
        how="inner",
        suffixes=("_pre", "_post"),
    )
    merged["shift"] = merged["position_post"] - merged["position_pre"]

    fig, axes = plt.subplots(2, 1, figsize=(14, 9), sharex=False)
    axes[0].scatter(
        pre19["position"],
        pre19["minus_log10_p"],
        s=18,
        color="#0072B2",
        marker="o",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.9,
        label="CAS before harmonization (hg19, circles)",
    )
    axes[0].scatter(
        post19["position"],
        post19["minus_log10_p"],
        s=24,
        color="#D55E00",
        marker="^",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.9,
        label="CAS after liftover (hg38, triangles)",
    )
    axes[0].set_title("Chromosome 19: 40-47 Mbp, CAS before and after harmonization")
    axes[0].set_xlabel("Genomic position")
    axes[0].set_ylabel(r"$-\log_{10}(p)$")
    axes[0].legend(loc="upper right")

    axes[1].scatter(
        merged["position_pre"],
        merged["shift"],
        s=18,
        color="#009E73",
        marker="s",
        edgecolors="black",
        linewidths=0.2,
        alpha=0.85,
        label="Position shift (squares)",
    )
    axes[1].axhline(0, color="black", linewidth=0.8, linestyle="--")
    axes[1].set_title("Chromosome 19: 40-47 Mbp coordinate shifts after liftover")
    axes[1].set_xlabel("Original hg19 position")
    axes[1].set_ylabel("hg38 - hg19 position shift")
    axes[1].legend(loc="upper right")

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def main() -> None:
    """Generate build-harmonized Miami plots and a zoomed comparison figure."""

    cas_pre_df = load_cas_for_liftover()
    cas_lifted_df = liftover_positions(cas_pre_df, LIFTOVER_CHAIN)

    ihd = load_gwas_summary(DATA_DIR / "IHD.tsv.gz", trait="IHD (hg38)")
    cas_harmonized = build_plot_dataset_from_dataframe(cas_lifted_df, "CAS lifted to hg38")

    create_miami_plot(
        cas_harmonized,
        ihd,
        TASK_DIR / "miami_all_chromosomes_harmonized_hg38.png",
        title="Miami plot on hg38 coordinates: lifted CAS (top) vs IHD (bottom)",
    )
    create_miami_plot(
        subset_to_chromosomes(cas_harmonized, [19]),
        subset_to_chromosomes(ihd, [19]),
        TASK_DIR / "miami_chr19_harmonized_hg38.png",
        title="Chromosome 19 Miami plot on hg38 coordinates: lifted CAS vs IHD",
    )

    make_zoom_comparison_plot(
        cas_pre_df,
        cas_lifted_df,
        TASK_DIR / "zoom_chr19_pre_vs_harmonized_cas.png",
    )
    make_shift_and_region_comparison_plot(
        cas_pre_df,
        cas_lifted_df,
        TASK_DIR / "diagnostic_chr19_liftover_shift_and_region.png",
    )
    make_requested_chr19_region_plot(
        cas_pre_df,
        cas_lifted_df,
        TASK_DIR / "zoom_chr19_40_47mbp_pre_vs_post.png",
    )


if __name__ == "__main__":
    main()