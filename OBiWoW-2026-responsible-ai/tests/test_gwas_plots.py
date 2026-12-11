from pathlib import Path
import sys
import shutil

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "code"))

import pandas as pd

from gwas_shared.gwas_plots import (
    PlotDataset,
    ReferenceMatchSummary,
    _normalize_chromosome,
    compute_genomic_x_positions,
    compute_sliding_window_summary,
    create_miami_plot,
    liftover_positions,
    summarize_reference_matches,
)


def test_normalize_chromosome_handles_common_labels() -> None:
    assert _normalize_chromosome("1") == 1
    assert _normalize_chromosome("chr19") == 19
    assert _normalize_chromosome("X") == 23
    assert _normalize_chromosome("MT") == 25
    assert _normalize_chromosome("not_a_chr") is None


def test_compute_genomic_x_positions_offsets_second_chromosome() -> None:
    df = pd.DataFrame(
        {
            "chromosome": [1, 1, 2, 2],
            "position": [10, 20, 5, 15],
            "p_value": [0.1, 0.01, 0.2, 0.001],
            "minus_log10_p": [1.0, 2.0, 0.7, 3.0],
        }
    )
    plotted, centers = compute_genomic_x_positions(df, chromosome_order=[1, 2])
    assert plotted.loc[plotted.index[0], "x"] == 10
    assert plotted.loc[plotted.index[2], "x"] == 25
    assert centers["chromosome"].tolist() == [1, 2]


def test_create_miami_plot_writes_output(tmp_path: Path) -> None:
    top = PlotDataset(
        trait="CAS",
        data=pd.DataFrame(
            {
                "chromosome": [19, 19],
                "position": [100, 200],
                "p_value": [1e-4, 1e-6],
                "minus_log10_p": [4.0, 6.0],
                "variant_id": ["a", "b"],
            }
        ),
    )
    bottom = PlotDataset(
        trait="IHD",
        data=pd.DataFrame(
            {
                "chromosome": [19, 19],
                "position": [150, 250],
                "p_value": [1e-3, 1e-5],
                "minus_log10_p": [3.0, 5.0],
                "variant_id": ["c", "d"],
            }
        ),
    )
    output = tmp_path / "miami.png"
    returned = create_miami_plot(top, bottom, output, chromosome=19, title="Test Miami")
    assert returned == output
    assert output.exists()
    assert output.stat().st_size > 0


def test_compute_sliding_window_summary_returns_expected_maxima() -> None:
    df = pd.DataFrame(
        {
            "chromosome": [1, 1, 1],
            "position": [10, 60, 120],
            "minus_log10_p": [2.0, 5.0, 3.0],
        }
    )
    summary = compute_sliding_window_summary(df, window_size=100, step_size=50, summary="max")
    first = summary.iloc[0].to_dict()
    second = summary.iloc[1].to_dict()
    assert first["chromosome"] == 1
    assert first["score"] == 5.0
    assert second["score"] == 5.0


def test_summarize_reference_matches_counts_allele_hits(tmp_path: Path) -> None:
    fasta = tmp_path / "chr21.fa"
    fasta.write_text(">chr21\nACGTACGT\n")
    import pysam

    pysam.faidx(str(fasta))

    df = pd.DataFrame(
        {
            "chromosome": [21, 21],
            "position": [1, 2],
            "effect_allele": ["A", "T"],
            "other_allele": ["G", "C"],
        }
    )
    summary = summarize_reference_matches(df, fasta, chromosome=21)
    assert isinstance(summary, ReferenceMatchSummary)
    assert summary.total_rows == 2
    assert summary.allele_pair_matches == 2


def test_liftover_positions_requires_liftover_binary() -> None:
    if shutil.which("liftOver") is None:
        return
    df = pd.DataFrame({"chromosome": [19], "position": [100000]})
    chain = Path("/workspaces/OBiWoW-2026-responsible-ai-lexnederbragt/OBiWoW-2026-responsible-ai/data/liftover/hg19ToHg38.over.chain.gz")
    lifted = liftover_positions(df, chain)
    assert list(lifted.columns) == ["chromosome", "position"]
    assert len(lifted) <= 1