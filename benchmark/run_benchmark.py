#!/usr/bin/env python3
"""
run_benchmark.py - run synteny tools on simulated genome pairs and score them against the truth.

  python3 run_benchmark.py --sim sim --out results \
      --tools gss,gss_fasta,nucmer,promer,mauve,mcscanx \
      --runner "conda run --no-capture-output -n {env}" \
      --env-mummer mummer3 --env-mauve pmauve --env-mcscanx mcscanx

Writes results/<sample>/<tool>/ (raw output, tool.log, run.json) and
results/scores.tsv (one row per sample x tool). Re-running skips tool runs that already
finished (delete a run folder or use --force to repeat it). A tool that crashes or times out
is recorded as failed, which is itself a result to report.

Scoring options: --tol (breakpoint and mapping tolerance, bp; default 5000),
--max-gap (gap allowed when joining a tool's adjacent blocks; default 100000),
--min-block (shortest block counted; default 5000), --step (sampling step for the mapping
metrics; default 1000).
"""
import argparse, csv, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_lib as B

COLS = ["sample", "base", "aa_div_target", "aa_div_realised", "tool", "status", "seconds", "peak_mb",
        "mapping_sensitivity", "mapping_error", "ref_covered", "bp_recall", "bp_precision", "bp_f1",
        "true_breakpoints", "pred_breakpoints", "inv_recall", "inv_precision", "partner_precision",
        "partner_recall", "raw_blocks", "merged_blocks"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim", required=True, help="folder written by simulate_genomes.py")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tools", default="gss,gss_fasta,nucmer,promer,mauve,mcscanx")
    ap.add_argument("--runner", default="conda run --no-capture-output -n {env}",
                    help="prefix for tools in conda environments; '' if all tools are on PATH")
    ap.add_argument("--env-mummer", default="mummer3"), ap.add_argument("--env-mauve", default="pmauve")
    ap.add_argument("--env-mcscanx", default="mcscanx"), ap.add_argument("--node", default="node")
    ap.add_argument("--timeout", type=int, default=7200, help="seconds per tool run")
    ap.add_argument("--samples", help="comma-separated subset of sample names")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--score-only", action="store_true")
    ap.add_argument("--tol", type=int, default=5000), ap.add_argument("--max-gap", type=int, default=100000)
    ap.add_argument("--min-block", type=int, default=5000), ap.add_argument("--step", type=int, default=1000)
    a = ap.parse_args()

    tools = [t.strip() for t in a.tools.split(",") if t.strip()]
    for t in tools:
        if t not in B.TOOLS:
            sys.exit(f"unknown tool {t}; choose from {', '.join(B.TOOLS)}")
    env = B.Env(a.runner, {"mummer": a.env_mummer, "mauve": a.env_mauve, "mcscanx": a.env_mcscanx}, a.node)
    samples = sorted(d for d in os.listdir(a.sim) if os.path.exists(os.path.join(a.sim, d, "meta.json")))
    if a.samples:
        want = set(a.samples.split(","))
        samples = [s for s in samples if s in want]
    if not samples:
        sys.exit(f"no samples in {a.sim}")
    os.makedirs(a.out, exist_ok=True)
    rows = []
    for n, sid in enumerate(samples, 1):
        sd = os.path.join(a.sim, sid)
        truth = B.load_truth(sd)
        for tool in tools:
            od = os.path.join(a.out, sid, tool)
            runf = os.path.join(od, "run.json")
            if a.score_only or (os.path.exists(runf) and not a.force):
                if not os.path.exists(runf):
                    continue
                run = json.load(open(runf))
                run["blocks"] = [tuple(b) for b in run.get("blocks", [])]
                run["anchors"] = [tuple(b) for b in run["anchors"]] if run.get("anchors") else None
                run["pairs"] = [tuple(p) for p in run["pairs"]] if run.get("pairs") else None
            else:
                print(f"[{n}/{len(samples)}] {sid}: {tool} ...", file=sys.stderr, flush=True)
                run = B.run_tool(tool, os.path.join(sd, "ref.fna"), os.path.join(sd, "ref.gff3"),
                                 os.path.join(sd, "query.fna"), os.path.join(sd, "query.gff3"), od, env, a.timeout)
                print(f"      {run['status']}, {run['seconds']:.1f} s, {run['peak_mb']:.0f} MB, {len(run['blocks'])} blocks", file=sys.stderr)
            row = {"sample": sid, "base": truth["meta"]["base"], "aa_div_target": truth["meta"]["aa_div_target"],
                   "aa_div_realised": truth["meta"]["aa_div_realised"], "tool": tool, "status": run["status"],
                   "seconds": round(run["seconds"], 2), "peak_mb": round(run["peak_mb"], 1)}
            if run["status"] == "ok":
                row.update(B.score_sample(truth, run["blocks"], run["pairs"], a.tol, a.step, a.max_gap, a.min_block, run.get("anchors")))
            rows.append(row)
    path = os.path.join(a.out, "scores.tsv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) and not math.isnan(v) else ("" if isinstance(v, float) else v))
                        for k, v in r.items()})
    print(f"\nScores: {path}", file=sys.stderr)
    summarise(rows)


def summarise(rows):
    """Print mean breakpoint F1 and mapping sensitivity per tool and divergence level."""
    levels = sorted({r["aa_div_target"] for r in rows})
    tools = list(dict.fromkeys(r["tool"] for r in rows))
    print("\nMean breakpoint F1 / mapping sensitivity (failed runs count as 0)")
    print("aa div %  " + "  ".join(f"{t:>18}" for t in tools))
    for lv in levels:
        cells = []
        for t in tools:
            rs = [r for r in rows if r["tool"] == t and r["aa_div_target"] == lv]
            f1 = [r.get("bp_f1", 0.0) if r["status"] == "ok" else 0.0 for r in rs]
            ms = [r.get("mapping_sensitivity", 0.0) if r["status"] == "ok" else 0.0 for r in rs]
            cells.append(f"{sum(f1) / len(f1):.2f} / {sum(ms) / len(ms):.2f}".rjust(18) if rs else " " * 18)
        print(f"{lv:>8.0f}  " + "  ".join(cells))


if __name__ == "__main__":
    main()
