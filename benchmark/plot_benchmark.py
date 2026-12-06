#!/usr/bin/env python3
"""
plot_benchmark.py - figures and summary table from run_benchmark.py's scores.tsv.

  python3 plot_benchmark.py --scores results/scores.tsv --out results/figures

Writes:
  benchmark_accuracy.png/.svg/.pdf   breakpoint F1, mapping sensitivity, inversion recall and
                                     run time against amino-acid divergence (mean, 95% CI)
  benchmark_partners.png/.svg/.pdf   gene-partner precision and recall (gene-based tools)
  summary_table.tsv                  mean +/- SD per tool and divergence level, with the number of
                                     successful runs (use for the manuscript's benchmark table)
Failed or timed-out runs count as 0 for accuracy metrics and are reported in the table.
"""
import argparse, csv, math, os
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LABEL = {"gss": "Genome Synteny Studio", "gss_fasta": "Genome Synteny Studio (FASTA only)",
         "nucmer": "MUMmer nucmer", "promer": "MUMmer promer", "mauve": "progressiveMauve", "mcscanx": "MCScanX",
         "mcscanx_sens": "MCScanX (DIAMOND --more-sensitive)"}
COLOR = {"gss": "#0072B2", "gss_fasta": "#56B4E9", "nucmer": "#E69F00", "promer": "#D55E00",
         "mauve": "#009E73", "mcscanx": "#CC79A7", "mcscanx_sens": "#8E3B78"}
METRICS = [("bp_f1", "Breakpoint F1"), ("mapping_sensitivity", "Correctly mapped (fraction)"),
           ("inv_recall", "Inversions recovered (fraction)"), ("seconds", "Run time (s)")]


def stats(v):
    v = [x for x in v if x is not None and not math.isnan(x)]
    if not v:
        return float("nan"), float("nan"), 0
    m = sum(v) / len(v)
    sd = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1)) if len(v) > 1 else 0.0
    return m, sd, len(v)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scores", required=True), ap.add_argument("--out", required=True)
    ap.add_argument("--dpi", type=int, default=600)
    ap.add_argument("--no-time", default="mauve", help="comma-separated tools left out of the run-time panel (e.g. run on another computer)")
    a = ap.parse_args()
    rows = list(csv.DictReader(open(a.scores), delimiter="\t"))
    os.makedirs(a.out, exist_ok=True)
    tools = list(dict.fromkeys(r["tool"] for r in rows))
    levels = sorted({float(r["aa_div_target"]) for r in rows})

    def values(tool, lv, key):
        out = []
        for r in rows:
            if r["tool"] != tool or float(r["aa_div_target"]) != lv:
                continue
            if r["status"] != "ok":
                out.append(float("nan") if key in ("seconds", "partner_precision", "partner_recall") else 0.0)
            else:
                out.append(float(r[key]) if r.get(key) not in (None, "") else float("nan"))
        return out

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.6))
    for ax, (key, title) in zip(axes.flat, METRICS):
        for t in tools:
            if key == "seconds" and t in a.no_time.split(","):
                continue
            xs, ms, lo, hi = [], [], [], []
            for lv in levels:
                m, sd, n = stats(values(t, lv, key))
                if n == 0:
                    continue
                ci = 1.96 * sd / math.sqrt(n) if n > 1 else 0.0
                xs.append(lv), ms.append(m), lo.append(m - ci), hi.append(m + ci)
            if not xs:
                continue
            ax.plot(xs, ms, "-o", color=COLOR.get(t, "#555"), label=LABEL.get(t, t), lw=1.4, ms=3.5)
            ax.fill_between(xs, lo, hi, color=COLOR.get(t, "#555"), alpha=0.15, lw=0)
        ax.set_xlabel("Amino-acid divergence (%)")
        ax.set_ylabel(title)
        if key == "seconds":
            ax.set_yscale("log")
        else:
            ax.set_ylim(-0.02, 1.02)
    for ax, letter in zip(axes.flat, "ABCD"):
        ax.text(-0.18, 1.04, letter, transform=ax.transAxes, fontsize=11, fontweight="bold")
    h, l = axes.flat[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    for ext in ("png", "svg", "pdf"):
        fig.savefig(os.path.join(a.out, f"benchmark_accuracy.{ext}"), dpi=a.dpi)
    plt.close(fig)

    ptools = [t for t in tools if any(r["tool"] == t and r.get("partner_precision") for r in rows)]
    if ptools:
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
        for ax, (key, title) in zip(axes, [("partner_precision", "Gene-partner precision"), ("partner_recall", "Gene-partner recall")]):
            for t in ptools:
                xs, ms = [], []
                for lv in levels:
                    m, sd, n = stats(values(t, lv, key))
                    if n:
                        xs.append(lv), ms.append(m)
                ax.plot(xs, ms, "-o", color=COLOR.get(t, "#555"), label=LABEL.get(t, t), lw=1.4, ms=3.5)
            ax.set_xlabel("Amino-acid divergence (%)"), ax.set_ylabel(title), ax.set_ylim(-0.02, 1.02)
        axes[0].legend(frameon=False)
        fig.tight_layout()
        for ext in ("png", "svg", "pdf"):
            fig.savefig(os.path.join(a.out, f"benchmark_partners.{ext}"), dpi=a.dpi)
        plt.close(fig)

    keys = ["bp_f1", "bp_recall", "bp_precision", "mapping_sensitivity", "mapping_error", "inv_recall",
            "partner_precision", "partner_recall", "seconds", "peak_mb"]
    with open(os.path.join(a.out, "summary_table.tsv"), "w") as fh:
        fh.write("tool\taa_div_target\truns_ok\truns_total\t" + "\t".join(keys) + "\n")
        for t in tools:
            for lv in levels:
                rs = [r for r in rows if r["tool"] == t and float(r["aa_div_target"]) == lv]
                ok = sum(r["status"] == "ok" for r in rs)
                cells = []
                for k in keys:
                    m, sd, n = stats(values(t, lv, k))
                    cells.append("" if n == 0 else (f"{m:.1f} ± {sd:.1f}" if k in ("seconds", "peak_mb") else f"{m:.3f} ± {sd:.3f}"))
                fh.write(f"{LABEL.get(t, t)}\t{lv:g}\t{ok}\t{len(rs)}\t" + "\t".join(cells) + "\n")
    print(f"Figures and summary_table.tsv written to {a.out}")


if __name__ == "__main__":
    main()
