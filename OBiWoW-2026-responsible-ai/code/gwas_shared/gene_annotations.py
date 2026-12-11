from __future__ import annotations

import gzip
import re
from pathlib import Path

import pandas as pd

from gwas_shared.gwas_plots import _normalize_chromosome


def _parse_gtf_attributes(text: str) -> dict[str, str]:
    """Parse the semicolon-separated attribute field from a GTF row."""

    attributes: dict[str, str] = {}
    for field in text.strip().split(";"):
        field = field.strip()
        if not field:
            continue
        match = re.match(r'([^ ]+) "(.*)"', field)
        if match:
            key, value = match.groups()
            attributes[key] = value
    return attributes


def load_genes_from_gtf(path: str | Path) -> pd.DataFrame:
    """Load gene intervals and names from a gzipped GTF annotation file."""

    path = Path(path)
    rows: list[dict[str, object]] = []

    with gzip.open(path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue

            seqname, _source, feature, start, end, _score, strand, _frame, attributes = fields
            if feature != "gene":
                continue

            attr = _parse_gtf_attributes(attributes)
            chromosome = _normalize_chromosome(seqname)
            if chromosome is None:
                continue

            rows.append(
                {
                    "chromosome": chromosome,
                    "start": int(start),
                    "end": int(end),
                    "gene_name": attr.get("gene_name", attr.get("gene_id", "")),
                    "gene_id": attr.get("gene_id", ""),
                    "strand": strand,
                }
            )

    genes = pd.DataFrame(rows)
    if genes.empty:
        return pd.DataFrame(columns=["chromosome", "start", "end", "gene_name", "gene_id", "strand"])
    genes = genes.drop_duplicates(subset=["chromosome", "start", "end", "gene_name"]).reset_index(drop=True)
    genes["chromosome"] = genes["chromosome"].astype(int)
    genes["start"] = genes["start"].astype(int)
    genes["end"] = genes["end"].astype(int)
    return genes


def select_lead_hits(
    gwas: pd.DataFrame,
    pvalue_threshold: float = 5e-8,
    min_distance_bp: int = 500_000,
    max_hits: int = 15,
) -> pd.DataFrame:
    """Select approximately independent lead hits for labeling."""

    hits = gwas[gwas["p_value"] <= pvalue_threshold].copy()
    hits = hits.sort_values("p_value", ascending=True)

    selected_rows: list[pd.Series] = []
    for _, row in hits.iterrows():
        keep = True
        for chosen in selected_rows:
            if row["chromosome"] == chosen["chromosome"] and abs(int(row["position"]) - int(chosen["position"])) < min_distance_bp:
                keep = False
                break
        if keep:
            selected_rows.append(row)
        if len(selected_rows) >= max_hits:
            break

    if selected_rows:
        return pd.DataFrame(selected_rows).reset_index(drop=True)
    return gwas.nsmallest(max_hits, "p_value").copy().reset_index(drop=True)


def match_hits_to_genes(
    hits: pd.DataFrame,
    genes: pd.DataFrame,
    max_distance_bp: int = 250_000,
) -> pd.DataFrame:
    """Map lead hits to overlapping or nearest genes for labeling."""

    label_rows: list[dict[str, object]] = []

    for _, hit in hits.iterrows():
        chrom_genes = genes[genes["chromosome"] == int(hit["chromosome"])].copy()
        if chrom_genes.empty:
            continue

        position = int(hit["position"])
        overlapping = chrom_genes[(chrom_genes["start"] <= position) & (chrom_genes["end"] >= position)]

        if not overlapping.empty:
            gene = overlapping.iloc[0]
        else:
            chrom_genes["distance"] = chrom_genes.apply(
                lambda row: min(abs(position - int(row["start"])), abs(position - int(row["end"]))),
                axis=1,
            )
            gene = chrom_genes.sort_values("distance").iloc[0]
            if int(gene["distance"]) > max_distance_bp:
                continue

        label_rows.append(
            {
                "chromosome": int(hit["chromosome"]),
                "position": position,
                "minus_log10_p": float(hit["minus_log10_p"]),
                "label": str(gene["gene_name"]),
            }
        )

    if not label_rows:
        return pd.DataFrame(columns=["chromosome", "position", "minus_log10_p", "label"])
    return pd.DataFrame(label_rows).drop_duplicates(subset=["chromosome", "position", "label"]).reset_index(drop=True)