from __future__ import annotations

from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "code"))

from gwas_shared.gwas_plots import (
    compute_sliding_window_summary,
    create_miami_plot,
    load_gwas_summary,
    subset_to_chromosomes,
)


DATA_DIR = REPO_ROOT / "data" / "gwas"
TASK_DIR = REPO_ROOT / "task2"
WINDOW_SIZE = 1_000_000
STEP_SIZE = 250_000


def main() -> None:
    """Generate exploratory Miami plots with sliding-window summary lines."""

    cas = load_gwas_summary(DATA_DIR / "CAS.tsv.gz", trait="CAS")
    ihd = load_gwas_summary(DATA_DIR / "IHD.tsv.gz", trait="IHD")

    cas_line = compute_sliding_window_summary(cas.data, window_size=WINDOW_SIZE, step_size=STEP_SIZE, summary="max")
    ihd_line = compute_sliding_window_summary(ihd.data, window_size=WINDOW_SIZE, step_size=STEP_SIZE, summary="max")

    create_miami_plot(
        cas,
        ihd,
        TASK_DIR / "miami_all_chromosomes_windowed.png",
        title="Miami plot with 1 Mb sliding-window max line: CAS (top) vs IHD (bottom)",
        top_line=cas_line,
        bottom_line=ihd_line,
    )

    cas_chr19 = subset_to_chromosomes(cas, [19])
    ihd_chr19 = subset_to_chromosomes(ihd, [19])
    cas_chr19_line = compute_sliding_window_summary(cas_chr19.data, window_size=WINDOW_SIZE, step_size=STEP_SIZE, summary="max")
    ihd_chr19_line = compute_sliding_window_summary(ihd_chr19.data, window_size=WINDOW_SIZE, step_size=STEP_SIZE, summary="max")

    create_miami_plot(
        cas_chr19,
        ihd_chr19,
        TASK_DIR / "miami_chr19_windowed.png",
        title="Chromosome 19 Miami plot with 1 Mb sliding-window max line: CAS vs IHD",
        top_line=cas_chr19_line,
        bottom_line=ihd_chr19_line,
    )


if __name__ == "__main__":
    main()