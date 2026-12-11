from __future__ import annotations

from pathlib import Path
import sys

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "code"))

from gwas_shared.gwas_plots import summarize_reference_matches


DATA_DIR = REPO_ROOT / "data" / "gwas"
REFERENCE_DIR = REPO_ROOT / "data" / "reference"
TASK_DIR = REPO_ROOT / "task2"


def load_chr21_with_alleles(path: Path, trait: str) -> pd.DataFrame:
    """Load chromosome 21 rows with the allele columns needed for build checks."""

    df = pd.read_csv(path, sep="\t", compression="gzip")
    df = df[df["chromosome"].astype(str) == "21"].copy()
    df["chromosome"] = 21
    df["position"] = pd.to_numeric(df["base_pair_location"], errors="coerce")
    df = df.dropna(subset=["position", "effect_allele", "other_allele"]).copy()
    df["position"] = df["position"].astype(int)
    df["trait"] = trait
    return df[["trait", "chromosome", "position", "effect_allele", "other_allele"]]


def main() -> None:
    """Compare chr21 GWAS alleles against local hg19 and hg38 chr21 references."""

    datasets = {
        "CAS": load_chr21_with_alleles(DATA_DIR / "CAS.tsv.gz", "CAS"),
        "IHD": load_chr21_with_alleles(DATA_DIR / "IHD.tsv.gz", "IHD"),
    }
    references = {
        "hg19": REFERENCE_DIR / "hg19-chr21.fa.gz",
        "hg38": REFERENCE_DIR / "hg38-chr21.fa.gz",
    }

    lines = [
        "# Reference build plausibility check on chromosome 21",
        "",
        "This is a heuristic check based on whether the reference base on chr21 matches one of the reported GWAS alleles.",
        "It cannot prove the original build, but it can indicate which local reference fits better.",
        "",
    ]

    for trait, df in datasets.items():
        lines.append(f"## {trait}")
        for ref_name, ref_path in references.items():
            summary = summarize_reference_matches(df, ref_path, chromosome=21)
            lines.append(f"- {ref_name}: total_rows={summary.total_rows}, allele_pair_matches={summary.allele_pair_matches}, complement_pair_matches={summary.complement_pair_matches}, exact_effect_matches={summary.exact_effect_matches}, exact_other_matches={summary.exact_other_matches}, either_pair_matches={summary.either_pair_matches}")
        lines.append("")

    output = TASK_DIR / "reference_build_check.md"
    output.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()