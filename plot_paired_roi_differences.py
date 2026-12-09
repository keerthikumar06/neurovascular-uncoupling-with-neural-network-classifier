"""Create dependency-free SVG plots of participant paired ROI differences."""
from __future__ import annotations

import argparse
import csv
import html
import random
from pathlib import Path

ROIS = [
    "IFG_triangularis", "IFG_opercularis", "Precentral",
    "STG_posterior", "Postcentral", "Intracalcarine",
]
FEATURES = [
    ("std_psc", "PSC variability (standard deviation)"),
    ("log_power_0.01_0.03", "Log power: 0.01–0.03 Hz"),
    ("log_power_0.03_0.1", "Log power: 0.03–0.10 Hz"),
]
WIDTH, HEIGHT = 1100, 740
LEFT, RIGHT = 320, 70
# Reserve a separate strip below the x-axis for the legend.
TOP, BOTTOM = 105, 130


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path,
                        default=Path("results/paired_roi_analysis/participant_paired_differences.csv"))
    parser.add_argument("--out", type=Path,
                        default=Path("results/paired_roi_analysis/figures"))
    args = parser.parse_args()
    with args.input.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    args.out.mkdir(parents=True, exist_ok=True)

    for feature, title in FEATURES:
        col = f"tumor_minus_contralateral_{feature}"
        data = {roi: [] for roi in ROIS}
        for row in rows:
            try:
                value = float(row[col])
            except (KeyError, ValueError, TypeError):
                continue
            if row["roi"] in data:
                data[row["roi"]].append(value)
        all_values = [v for vals in data.values() for v in vals]
        if not all_values:
            raise SystemExit(f"No values found for {feature} in {args.input}")
        lo, hi = min(all_values), max(all_values)
        span = hi - lo or 1.0
        lo -= 0.12 * span
        hi += 0.12 * span
        plot_left, plot_right = LEFT, WIDTH - RIGHT
        plot_top, plot_bottom = TOP, HEIGHT - BOTTOM
        x = lambda v: plot_left + (v - lo) / (hi - lo) * (plot_right - plot_left)
        band = (plot_bottom - plot_top) / len(ROIS)
        zero_x = x(0.0)

        pieces = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" viewBox="0 0 {WIDTH} {HEIGHT}">',
                  '<rect width="100%" height="100%" fill="white"/>',
                  '<style>text{font-family:Arial,sans-serif;fill:#182230}.small{font-size:14px}.axis{font-size:13px}.title{font-size:24px;font-weight:700}.subtitle{font-size:15px;fill:#475467}</style>',
                  f'<text x="{WIDTH/2}" y="38" text-anchor="middle" class="title">{html.escape(title)}</text>',
                  f'<text x="{WIDTH/2}" y="65" text-anchor="middle" class="subtitle">Tumor-side minus contralateral; one dot per participant (n up to 32)</text>']
        # Grid and numeric ticks.
        tick_count = 6
        for i in range(tick_count + 1):
            value = lo + (hi - lo) * i / tick_count
            xpos = x(value)
            pieces.append(f'<line x1="{xpos:.1f}" y1="{plot_top}" x2="{xpos:.1f}" y2="{plot_bottom}" stroke="#e4e7ec"/>')
            pieces.append(f'<text x="{xpos:.1f}" y="{plot_bottom+24}" text-anchor="middle" class="axis">{value:.2f}</text>')
        pieces.append(f'<line x1="{zero_x:.1f}" y1="{plot_top-8}" x2="{zero_x:.1f}" y2="{plot_bottom}" stroke="#344054" stroke-width="2" stroke-dasharray="7 5"/>')
        rng = random.Random(42)
        for i, roi in enumerate(ROIS):
            center_y = plot_top + band * (i + 0.5)
            pieces.append(f'<text x="{LEFT-14}" y="{center_y+5:.1f}" text-anchor="end" class="small">{html.escape(roi)}</text>')
            vals = data[roi]
            for value in vals:
                jitter = rng.uniform(-band * 0.25, band * 0.25)
                pieces.append(f'<circle cx="{x(value):.1f}" cy="{center_y+jitter:.1f}" r="4" fill="#168aad" fill-opacity="0.42"/>')
            if vals:
                # Bootstrap percentile interval over participants; deterministic per feature/ROI.
                brng = random.Random(f"{feature}:{roi}")
                means = [sum(brng.choice(vals) for _ in vals) / len(vals) for _ in range(5000)]
                means.sort()
                ci_low, ci_high = means[124], means[4874]
                mean = sum(vals) / len(vals)
                y = center_y
                pieces.append(f'<line x1="{x(ci_low):.1f}" y1="{y:.1f}" x2="{x(ci_high):.1f}" y2="{y:.1f}" stroke="#b42318" stroke-width="4"/>')
                pieces.append(f'<line x1="{x(ci_low):.1f}" y1="{y-7:.1f}" x2="{x(ci_low):.1f}" y2="{y+7:.1f}" stroke="#b42318" stroke-width="2"/>')
                pieces.append(f'<line x1="{x(ci_high):.1f}" y1="{y-7:.1f}" x2="{x(ci_high):.1f}" y2="{y+7:.1f}" stroke="#b42318" stroke-width="2"/>')
                pieces.append(f'<path d="M {x(mean):.1f} {y-8:.1f} L {x(mean)+8:.1f} {y:.1f} L {x(mean):.1f} {y+8:.1f} L {x(mean)-8:.1f} {y:.1f} Z" fill="#b42318" stroke="white" stroke-width="1"/>')
            pieces.append(f'<line x1="{plot_left}" y1="{plot_top + band*(i+1):.1f}" x2="{plot_right}" y2="{plot_top + band*(i+1):.1f}" stroke="#f2f4f7"/>')
        legend_y = HEIGHT - 45
        pieces.extend([
            f'<line x1="{plot_left}" y1="{plot_bottom}" x2="{plot_right}" y2="{plot_bottom}" stroke="#667085"/>',
            f'<text x="{(plot_left+plot_right)/2}" y="{plot_bottom+55}" text-anchor="middle" class="small">Feature difference (zero line = no average side difference)</text>',
            # Centered legend in its own reserved strip, well below tick labels.
            f'<circle cx="{WIDTH/2-155}" cy="{legend_y}" r="5" fill="#168aad" fill-opacity="0.55"/><text x="{WIDTH/2-142}" y="{legend_y+5}" class="axis">participants</text>',
            f'<line x1="{WIDTH/2+20}" y1="{legend_y}" x2="{WIDTH/2+56}" y2="{legend_y}" stroke="#b42318" stroke-width="3"/><path d="M {WIDTH/2+38} {legend_y-8} l 8 8 -8 8 -8 -8 Z" fill="#b42318"/><text x="{WIDTH/2+66}" y="{legend_y+5}" class="axis">mean and 95% bootstrap CI</text>',
            '<text x="320" y="95" class="axis">← lower on tumor side</text>',
            f'<text x="{plot_right}" y="95" text-anchor="end" class="axis">higher on tumor side →</text>',
            '</svg>',
        ])
        output = args.out / f"paired_difference_{feature}.svg"
        output.write_text("\n".join(pieces), encoding="utf-8")
        print(f"Saved {output}")


if __name__ == "__main__":
    main()
