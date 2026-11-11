#!/usr/bin/env python3
"""Plot a thesis summary from the per-hypothesis signal cutflow CSV files.

Run ``python3 cutflow/make_cutflow.py --all`` from the Signal directory first.
The default plot uses the final nominal-
weight row, including pileup, charm-tagging, and photon-ID event weights.  The
optional selection plot uses the unweighted cumulative efficiency at the final
DeltaR selection, exactly as reported by the detailed cutflow table.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import re

import ROOT  # type: ignore


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_OUTPUT = SCRIPT_DIR / "thesis_signal_efficiency_summary.pdf"
SAMPLE_CUTFLOW = re.compile(
    r"cutflow_signal_M(?P<mass>\d+)_(?P<coupling>f(?:0p1|0p5|1p0))\.csv"
)

METRICS = {
    "corrected": (
        "12",
        "cumulative_weighted_percent",
        "Nominal-weight effective efficiency",
    ),
    "selection": (
        "11",
        "cumulative_efficiency_percent",
        "Signal selection efficiency",
    ),
}

STYLES = {
    "f0p1": (ROOT.kBlue + 1, 20, "f = 0.1"),
    "f0p5": (ROOT.kGreen + 2, 21, "f = 0.5"),
    "f1p0": (ROOT.kRed + 1, 22, "f = 1.0"),
}


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=SCRIPT_DIR,
        help="directory containing cutflow_signal_M<mass>_<coupling>.csv files",
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--metric",
        choices=METRICS,
        default="corrected",
        help="corrected includes nominal PU, c-tag, and photon-ID weights",
    )
    parser.add_argument(
        "--png",
        action="store_true",
        help="also write a PNG next to the requested output",
    )
    return parser.parse_args()


def read_rows(
    input_dir: Path, metric: str
) -> dict[str, list[tuple[float, float]]]:
    target_step, value_field, _ = METRICS[metric]
    grouped: dict[str, list[tuple[float, float]]] = {key: [] for key in STYLES}
    paths = sorted(input_dir.glob("cutflow_signal_M*_f*.csv"))
    if not paths:
        raise RuntimeError(
            f"No per-hypothesis cutflows found in {input_dir}; "
            "run `python3 cutflow/make_cutflow.py --all --output-dir cutflow` "
            "from the Signal directory first"
        )
    for path in paths:
        match = SAMPLE_CUTFLOW.fullmatch(path.name)
        if not match:
            continue
        with path.open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        row = next((item for item in rows if item.get("step") == target_step), None)
        if row is None or value_field not in row:
            raise RuntimeError(
                f"{path} has no cutflow step {target_step} or column {value_field}"
            )
        grouped[match["coupling"]].append(
            (float(match["mass"]), float(row[value_field]) / 100.0)
        )

    for coupling in grouped:
        grouped[coupling].sort()
    missing_couplings = {key for key, points in grouped.items() if not points}
    if missing_couplings:
        raise RuntimeError(
            "No points found for coupling(s): " + ", ".join(sorted(missing_couplings))
        )
    return grouped


def make_plot(
    grouped: dict[str, list[tuple[float, float]]],
    metric: str,
    output: Path,
    write_png: bool,
) -> None:
    _, _, y_title = METRICS[metric]
    points = [point for rows in grouped.values() for point in rows]
    x_min = min(mass for mass, _ in points) - 100.0
    x_max = max(mass for mass, _ in points) + 100.0
    y_min = max(0.0, min(value for _, value in points) - 0.025)
    y_max = max(value for _, value in points) + 0.025

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptTitle(0)
    ROOT.gStyle.SetLineWidth(2)
    ROOT.gStyle.SetFrameLineWidth(3)
    ROOT.gStyle.SetPadTickX(1)
    ROOT.gStyle.SetPadTickY(1)

    canvas = ROOT.TCanvas("c_signal_efficiency_summary", "", 900, 700)
    canvas.SetLeftMargin(0.13)
    canvas.SetRightMargin(0.04)
    canvas.SetBottomMargin(0.12)
    canvas.SetTopMargin(0.09)
    canvas.SetTicks(1, 1)
    canvas.SetGrid(1, 1)

    frame = canvas.DrawFrame(x_min, y_min, x_max, y_max)
    frame.SetTitle(f";m_{{c^{{*}}}} [GeV];{y_title}")
    frame.GetXaxis().SetTitleSize(0.050)
    frame.GetYaxis().SetTitleSize(0.050)
    frame.GetXaxis().SetLabelSize(0.048)
    frame.GetYaxis().SetLabelSize(0.048)
    frame.GetXaxis().SetTitleOffset(1.05)
    frame.GetYaxis().SetTitleOffset(1.20)
    frame.GetYaxis().SetNdivisions(505)

    legend = ROOT.TLegend(0.65, 0.18, 0.88, 0.36)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextSize(0.040)
    graphs = []
    for coupling in ("f0p1", "f0p5", "f1p0"):
        color, marker, label = STYLES[coupling]
        rows = grouped[coupling]
        graph = ROOT.TGraph(len(rows))
        for index, (mass, efficiency) in enumerate(rows):
            graph.SetPoint(index, mass, efficiency)
        graph.SetLineColor(color)
        graph.SetMarkerColor(color)
        graph.SetMarkerStyle(marker)
        graph.SetMarkerSize(1.2)
        graph.SetLineWidth(3)
        graph.Draw("LP SAME")
        legend.AddEntry(graph, label, "lp")
        graphs.append(graph)
    legend.Draw()

    label = ROOT.TLatex()
    label.SetNDC()
    label.SetTextFont(62)
    label.SetTextSize(0.052)
    label.DrawLatex(0.13, 0.94, "CMS")
    label.SetTextFont(52)
    label.SetTextSize(0.043)
    label.DrawLatex(0.225, 0.94, "Private work (Simulation)")
    label.SetTextFont(42)
    label.SetTextSize(0.043)
    label.SetTextAlign(31)
    label.DrawLatex(0.96, 0.94, "41.8 fb^{-1} (13 TeV)")

    output.parent.mkdir(parents=True, exist_ok=True)
    canvas.SaveAs(str(output))
    if write_png:
        canvas.SaveAs(str(output.with_suffix(".png")))


def main() -> int:
    args = arguments()
    try:
        grouped = read_rows(args.input_dir, args.metric)
        make_plot(grouped, args.metric, args.output, args.png)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}")
        return 1
    print(f"Wrote {args.metric} signal-efficiency summary to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
