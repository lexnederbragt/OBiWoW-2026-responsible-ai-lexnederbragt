from __future__ import annotations

from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "code"))

from gwas_shared.gwas_plots import create_miami_plot, load_gwas_summary


DATA_DIR = REPO_ROOT / "data" / "gwas"
TASK_DIR = REPO_ROOT / "task2"


def main() -> None:
    """Generate the task 2 Miami plot figures from the CAS and IHD GWAS files."""

    cas = load_gwas_summary(DATA_DIR / "CAS.tsv.gz", trait="CAS")
    ihd = load_gwas_summary(DATA_DIR / "IHD.tsv.gz", trait="IHD")

    create_miami_plot(
        cas,
        ihd,
        TASK_DIR / "miami_all_chromosomes.png",
        title="Miami plot comparing CAS (top) and IHD (bottom)",
    )
    create_miami_plot(
        cas,
        ihd,
        TASK_DIR / "miami_chr19.png",
        chromosome=19,
        title="Miami plot for chromosome 19: CAS (top) vs IHD (bottom)",
    )


if __name__ == "__main__":
    main()