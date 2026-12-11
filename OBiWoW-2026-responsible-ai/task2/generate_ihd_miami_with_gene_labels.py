from __future__ import annotations

from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "code"))

from gwas_shared.gene_annotations import load_genes_from_gtf, match_hits_to_genes, select_lead_hits
from gwas_shared.gwas_plots import create_miami_plot, load_gwas_summary, subset_to_chromosomes


DATA_DIR = REPO_ROOT / "data" / "gwas"
ANNOTATION_DIR = REPO_ROOT / "data" / "annotation"
TASK_DIR = REPO_ROOT / "task2"


def main() -> None:
    """Generate IHD Miami-style plots annotated with nearby gene labels."""

    ihd = load_gwas_summary(DATA_DIR / "IHD.tsv.gz", trait="IHD")
    genes = load_genes_from_gtf(ANNOTATION_DIR / "gencode.v50.primary_assembly.genes.gtf.gz")

    all_hits = select_lead_hits(ihd.data, pvalue_threshold=5e-8, min_distance_bp=500_000, max_hits=12)
    all_labels = match_hits_to_genes(all_hits, genes, max_distance_bp=250_000)

    create_miami_plot(
        top=ihd,
        bottom=ihd,
        output_path=TASK_DIR / "miami_ihd_gene_labels.png",
        title="IHD Miami-style plot with lead-hit gene labels",
        top_labels=all_labels,
        bottom_labels=all_labels,
    )

    ihd_chr19 = subset_to_chromosomes(ihd, [19])
    chr19_hits = select_lead_hits(ihd_chr19.data, pvalue_threshold=5e-8, min_distance_bp=250_000, max_hits=10)
    chr19_labels = match_hits_to_genes(chr19_hits, genes, max_distance_bp=250_000)

    create_miami_plot(
        top=ihd_chr19,
        bottom=ihd_chr19,
        output_path=TASK_DIR / "miami_ihd_chr19_gene_labels.png",
        title="Chromosome 19 IHD Miami-style plot with gene labels",
        top_labels=chr19_labels,
        bottom_labels=chr19_labels,
    )


if __name__ == "__main__":
    main()