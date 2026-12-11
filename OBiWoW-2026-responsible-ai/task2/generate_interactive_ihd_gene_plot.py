from __future__ import annotations

from pathlib import Path
import json
import math
import sys

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "code"))

from gwas_shared.gene_annotations import load_genes_from_gtf, match_hits_to_genes, select_lead_hits
from gwas_shared.gwas_plots import compute_genomic_x_positions, load_gwas_summary


DATA_DIR = REPO_ROOT / "data" / "gwas"
ANNOTATION_DIR = REPO_ROOT / "data" / "annotation"
TASK_DIR = REPO_ROOT / "task2"
OUTPUT_HTML = TASK_DIR / "interactive_ihd_gene_labels.html"
ZOOM_LABEL_SPAN_BP = 150_000_000
MAX_RENDER_POINTS = 30_000
MAX_LABEL_HITS = 120
LABEL_MIN_DISTANCE_BP = 250_000


def _prepare_points() -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]], float, float]:
    ihd = load_gwas_summary(DATA_DIR / "IHD.tsv.gz", trait="IHD")
    genes = load_genes_from_gtf(ANNOTATION_DIR / "gencode.v50.primary_assembly.genes.gtf.gz")

    chromosome_order = sorted(ihd.data["chromosome"].dropna().unique().tolist())
    plotted, centers = compute_genomic_x_positions(ihd.data, chromosome_order=chromosome_order)
    lead_hits = select_lead_hits(
        ihd.data,
        pvalue_threshold=5e-8,
        min_distance_bp=LABEL_MIN_DISTANCE_BP,
        max_hits=MAX_LABEL_HITS,
    )
    labels = match_hits_to_genes(lead_hits, genes, max_distance_bp=250_000)
    if not labels.empty:
        label_plot, _ = compute_genomic_x_positions(labels, chromosome_order=chromosome_order)
    else:
        label_plot = pd.DataFrame(columns=["chromosome", "position", "minus_log10_p", "label", "x"])

    display_points = plotted.copy()
    if len(display_points) > MAX_RENDER_POINTS:
        lead_index = set(lead_hits.index.tolist())
        background = display_points.loc[~display_points.index.isin(lead_index)].copy()
        if len(background) > 0:
            step = max(1, math.ceil(len(background) / max(1, MAX_RENDER_POINTS - len(lead_index))))
            background = background.iloc[::step].copy()
        highlighted = display_points.loc[display_points.index.isin(lead_index)].copy()
        display_points = (
            pd.concat([highlighted, background], ignore_index=False)
            .sort_values(["chromosome", "position"], kind="mergesort")
            .reset_index(drop=True)
        )

    points = [
        {
            "x": int(row.x),
            "y": float(row.minus_log10_p),
            "chromosome": int(row.chromosome),
            "position": int(row.position),
            "p_value": float(row.p_value),
            "variant_id": "" if pd.isna(row.variant_id) else str(row.variant_id),
            "is_highlighted": bool(row.p_value <= 5e-8),
        }
        for row in display_points.itertuples(index=False)
    ]
    centers_payload = [
        {"chromosome": int(row.chromosome), "center": float(row.center)}
        for row in centers.itertuples(index=False)
    ]
    labels_payload = [
        {
            "x": int(row.x),
            "y": float(row.minus_log10_p),
            "chromosome": int(row.chromosome),
            "position": int(row.position),
            "label": str(row.label),
        }
        for row in label_plot.itertuples(index=False)
    ]

    return points, centers_payload, labels_payload, float(plotted["x"].min()), float(plotted["x"].max())


def _build_html(points: list[dict[str, object]], centers: list[dict[str, object]], labels: list[dict[str, object]], x_min: float, x_max: float) -> str:
    max_y = max(
        max((point["y"] for point in points), default=1.0),
        max((label["y"] for label in labels), default=1.0),
    )
    y_max = max(8.0, math.ceil(max_y + 1.0))
    return f"""<!DOCTYPE html>
<html lang=\"en\">
<head>
  <meta charset=\"utf-8\" />
  <title>Interactive IHD gene-labeled Manhattan plot</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 0; padding: 0; background: #fafafa; color: #111; }}
    .container {{ max-width: 1500px; margin: 0 auto; padding: 20px; }}
    h1 {{ margin-bottom: 0.3rem; }}
    p {{ max-width: 1100px; }}
    #controls {{ display: flex; gap: 24px; align-items: center; flex-wrap: wrap; margin-bottom: 12px; }}
    #plot-wrap {{ background: white; border: 1px solid #ddd; padding: 12px; box-shadow: 0 1px 3px rgba(0,0,0,0.08); }}
    canvas {{ width: 100%; height: auto; border: 1px solid #ccc; cursor: crosshair; }}
    #status {{ font-size: 0.95rem; margin-top: 8px; color: #333; }}
    #tooltip {{ position: fixed; pointer-events: none; background: rgba(0,0,0,0.85); color: white; padding: 8px 10px; border-radius: 4px; font-size: 12px; display: none; z-index: 10; white-space: nowrap; }}
    button {{ padding: 6px 10px; font-size: 14px; }}
    code {{ background: #f2f2f2; padding: 0 4px; }}
  </style>
</head>
<body>
  <div class=\"container\">
    <h1>Interactive IHD Manhattan plot with zoom-dependent gene labels</h1>
    <p>
      Drag to zoom into a genomic region. Double-click to zoom back out. Gene annotations are hidden at the full-genome view
      and appear only when the visible genomic span is at most <code>{ZOOM_LABEL_SPAN_BP:,}</code> cumulative base pairs.
    </p>
    <div id=\"controls\">
      <button id=\"reset\" type=\"button\">Reset zoom</button>
      <button id=\"zoom-out\" type=\"button\">Zoom out ×2</button>
      <button id=\"back\" type=\"button\">Back</button>
      <label><input id=\"label-toggle\" type=\"checkbox\" checked /> Show gene annotations when zoomed in</label>
    </div>
    <div id=\"plot-wrap\">
      <canvas id=\"plot\" width=\"1400\" height=\"800\"></canvas>
      <div id=\"status\"></div>
    </div>
  </div>
  <div id=\"tooltip\"></div>
  <script>
    const points = {json.dumps(points, separators=(",", ":"))};
    const centers = {json.dumps(centers, separators=(",", ":"))};
    const labels = {json.dumps(labels, separators=(",", ":"))};
    const GENOME_WIDE = {-math.log10(5e-8)};
    const LABEL_THRESHOLD = {ZOOM_LABEL_SPAN_BP};
    const fullView = {{ xMin: {x_min}, xMax: {x_max}, yMin: 0, yMax: {y_max} }};
    let view = {{ ...fullView }};

    const canvas = document.getElementById('plot');
    const ctx = canvas.getContext('2d');
    const tooltip = document.getElementById('tooltip');
    const status = document.getElementById('status');
    const resetButton = document.getElementById('reset');
    const zoomOutButton = document.getElementById('zoom-out');
    const backButton = document.getElementById('back');
    const labelToggle = document.getElementById('label-toggle');
    const padding = {{ left: 70, right: 25, top: 30, bottom: 70 }};
    const plotWidth = canvas.width - padding.left - padding.right;
    const plotHeight = canvas.height - padding.top - padding.bottom;
    let dragStart = null;
    let dragCurrent = null;
    const viewHistory = [];

    function xToCanvas(x) {{
      return padding.left + ((x - view.xMin) / (view.xMax - view.xMin)) * plotWidth;
    }}

    function yToCanvas(y) {{
      return padding.top + plotHeight - ((y - view.yMin) / (view.yMax - view.yMin)) * plotHeight;
    }}

    function canvasToX(px) {{
      return view.xMin + ((px - padding.left) / plotWidth) * (view.xMax - view.xMin);
    }}

    function visibleSpan() {{
      return view.xMax - view.xMin;
    }}

    function pushHistory() {{
      viewHistory.push({{ ...view }});
      if (viewHistory.length > 50) {{
        viewHistory.shift();
      }}
    }}

    function zoomOut(factor) {{
      pushHistory();
      const center = (view.xMin + view.xMax) / 2;
      const span = (view.xMax - view.xMin) * factor;
      view.xMin = Math.max(fullView.xMin, center - span / 2);
      view.xMax = Math.min(fullView.xMax, center + span / 2);
      if (view.xMin === fullView.xMin || view.xMax === fullView.xMax) {{
        view.xMin = fullView.xMin;
        view.xMax = fullView.xMax;
      }}
      render();
    }}

    function clear() {{
      ctx.clearRect(0, 0, canvas.width, canvas.height);
      ctx.fillStyle = '#ffffff';
      ctx.fillRect(0, 0, canvas.width, canvas.height);
    }}

    function drawAxes() {{
      ctx.strokeStyle = '#333';
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(padding.left, padding.top);
      ctx.lineTo(padding.left, padding.top + plotHeight);
      ctx.lineTo(padding.left + plotWidth, padding.top + plotHeight);
      ctx.stroke();

      ctx.font = '12px Arial';
      ctx.fillStyle = '#111';
      ctx.textAlign = 'center';
      centers.forEach((item) => {{
        if (item.center < view.xMin || item.center > view.xMax) return;
        const cx = xToCanvas(item.center);
        ctx.fillText(String(item.chromosome), cx, padding.top + plotHeight + 20);
      }});

      ctx.save();
      ctx.translate(18, padding.top + plotHeight / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.fillText('-log10(p)', 0, 0);
      ctx.restore();
      ctx.fillText('Chromosome', padding.left + plotWidth / 2, canvas.height - 18);

      ctx.setLineDash([5, 4]);
      ctx.strokeStyle = '#888';
      const y = yToCanvas(GENOME_WIDE);
      ctx.beginPath();
      ctx.moveTo(padding.left, y);
      ctx.lineTo(padding.left + plotWidth, y);
      ctx.stroke();
      ctx.setLineDash([]);
    }}

    function drawPoints() {{
      for (const point of points) {{
        if (point.x < view.xMin || point.x > view.xMax || point.y < view.yMin || point.y > view.yMax) continue;
        const x = xToCanvas(point.x);
        const y = yToCanvas(point.y);
        ctx.fillStyle = point.is_highlighted ? '#D62728' : (point.chromosome % 2 === 0 ? '#A0CBE8' : '#4C78A8');
        ctx.beginPath();
        ctx.arc(x, y, point.is_highlighted ? 3.0 : 1.8, 0, Math.PI * 2);
        ctx.fill();
      }}
    }}

    function drawLabels() {{
      if (!labelToggle.checked || visibleSpan() > LABEL_THRESHOLD) return;
      ctx.font = '12px Arial';
      ctx.fillStyle = '#111';
      ctx.textAlign = 'center';
      ctx.strokeStyle = 'rgba(0, 0, 0, 0.35)';
      ctx.lineWidth = 0.8;
      for (const item of labels) {{
        if (item.x < view.xMin || item.x > view.xMax || item.y < view.yMin || item.y > view.yMax) continue;
        const x = xToCanvas(item.x);
        const y = yToCanvas(item.y);
        const labelY = Math.max(padding.top + 12, y - 10);
        ctx.beginPath();
        ctx.moveTo(x, y - 2);
        ctx.lineTo(x, labelY + 2);
        ctx.stroke();
        ctx.fillText(item.label, x, labelY);
      }}
    }}

    function drawSelection() {{
      if (!dragStart || !dragCurrent) return;
      const x = Math.min(dragStart.x, dragCurrent.x);
      const w = Math.abs(dragStart.x - dragCurrent.x);
      ctx.fillStyle = 'rgba(100, 149, 237, 0.2)';
      ctx.strokeStyle = 'rgba(65, 105, 225, 0.9)';
      ctx.fillRect(x, padding.top, w, plotHeight);
      ctx.strokeRect(x, padding.top, w, plotHeight);
    }}

    function render() {{
      clear();
      drawAxes();
      drawPoints();
      drawLabels();
      drawSelection();
      const labelsVisible = labelToggle.checked && visibleSpan() <= LABEL_THRESHOLD;
      status.textContent = `Visible span: ${{Math.round(visibleSpan()).toLocaleString()}} bp | Gene labels: ${{labelsVisible ? 'shown' : 'hidden'}}`;
    }}

    function nearestPoint(mx, my) {{
      let best = null;
      let bestDist = 12;
      for (const point of points) {{
        if (point.x < view.xMin || point.x > view.xMax || point.y < view.yMin || point.y > view.yMax) continue;
        const px = xToCanvas(point.x);
        const py = yToCanvas(point.y);
        const d = Math.hypot(px - mx, py - my);
        if (d < bestDist) {{
          bestDist = d;
          best = {{ ...point, px, py }};
        }}
      }}
      return best;
    }}

    canvas.addEventListener('mousedown', (event) => {{
      const rect = canvas.getBoundingClientRect();
      const x = (event.clientX - rect.left) * (canvas.width / rect.width);
      if (x < padding.left || x > padding.left + plotWidth) return;
      dragStart = {{ x }};
      dragCurrent = {{ x }};
    }});

    canvas.addEventListener('mousemove', (event) => {{
      const rect = canvas.getBoundingClientRect();
      const mx = (event.clientX - rect.left) * (canvas.width / rect.width);
      const my = (event.clientY - rect.top) * (canvas.height / rect.height);

      if (dragStart) {{
        dragCurrent = {{ x: Math.max(padding.left, Math.min(padding.left + plotWidth, mx)) }};
        render();
        return;
      }}

      const point = nearestPoint(mx, my);
      if (!point) {{
        tooltip.style.display = 'none';
        return;
      }}
      tooltip.style.display = 'block';
      tooltip.style.left = `${{event.clientX + 14}}px`;
      tooltip.style.top = `${{event.clientY + 14}}px`;
      const variantLine = point.variant_id ? '<br>' + point.variant_id : '';
      tooltip.innerHTML = `chr${{point.chromosome}}:${{point.position.toLocaleString()}}<br>-log10(p): ${{point.y.toFixed(2)}}<br>p: ${{point.p_value.toExponential(3)}}${{variantLine}}`;
    }});

    canvas.addEventListener('mouseup', () => {{
      if (!dragStart || !dragCurrent) return;
      const minPx = Math.min(dragStart.x, dragCurrent.x);
      const maxPx = Math.max(dragStart.x, dragCurrent.x);
      if (maxPx - minPx > 8) {{
        pushHistory();
        view.xMin = Math.max(fullView.xMin, canvasToX(minPx));
        view.xMax = Math.min(fullView.xMax, canvasToX(maxPx));
      }}
      dragStart = null;
      dragCurrent = null;
      render();
    }});

    canvas.addEventListener('mouseleave', () => {{
      tooltip.style.display = 'none';
      if (dragStart) {{
        dragStart = null;
        dragCurrent = null;
        render();
      }}
    }});

    canvas.addEventListener('dblclick', () => {{
      view = {{ ...fullView }};
      render();
    }});

    resetButton.addEventListener('click', () => {{
      pushHistory();
      view = {{ ...fullView }};
      render();
    }});

    zoomOutButton.addEventListener('click', () => {{
      zoomOut(2);
    }});

    backButton.addEventListener('click', () => {{
      const previous = viewHistory.pop();
      if (!previous) return;
      view = previous;
      render();
    }});

    labelToggle.addEventListener('change', render);
    render();
  </script>
</body>
</html>
"""


def main() -> None:
    """Generate a self-contained interactive HTML Manhattan plot for IHD."""

    points, centers, labels, x_min, x_max = _prepare_points()
    html = _build_html(points, centers, labels, x_min, x_max)
    OUTPUT_HTML.write_text(html, encoding="utf-8")


if __name__ == "__main__":
    main()