#!/usr/bin/env python3
"""
runtime_scaling.py - run time and peak memory of Genome Synteny Studio for 2-5 genomes.

  python3 runtime_scaling.py --sim sim --out scaling.tsv [--repeats 3] [--fasta-only]

Uses the reference and up to four simulated query genomes from simulate_genomes.py
(samples taken in name order). The command-line runner uses the same engine as the web page;
browser timings can be read from the "computed in" note on the results page.
"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_lib as B


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim", required=True), ap.add_argument("--out", required=True)
    ap.add_argument("--repeats", type=int, default=3), ap.add_argument("--node", default="node")
    ap.add_argument("--fasta-only", action="store_true")
    a = ap.parse_args()
    samples = sorted(d for d in os.listdir(a.sim) if os.path.exists(os.path.join(a.sim, d, "meta.json")))
    if len(samples) < 4:
        print("note: fewer than 4 samples; scaling stops at", len(samples) + 1, "genomes", file=sys.stderr)
    ref = os.path.join(a.sim, samples[0])
    work = os.path.join(os.path.dirname(os.path.abspath(a.out)) or ".", "scaling_work")
    os.makedirs(work, exist_ok=True)
    rows = ["genomes\trepeat\tseconds\tpeak_mb\tmode"]
    for n in range(2, min(5, len(samples) + 1) + 1):
        args = [a.node, os.path.join(B.REPO, "cli", "gss_cli.js"), "--out", "out", "--no-rotate",
                "--genome", "ref", os.path.abspath(os.path.join(ref, "ref.fna"))] + \
               ([] if a.fasta_only else [os.path.abspath(os.path.join(ref, "ref.gff3"))])
        for i, s in enumerate(samples[:n - 1]):
            d = os.path.join(a.sim, s)
            args += ["--genome", f"q{i + 1}", os.path.abspath(os.path.join(d, "query.fna"))] + \
                    ([] if a.fasta_only else [os.path.abspath(os.path.join(d, "query.gff3"))])
        for r in range(1, a.repeats + 1):
            ok, sec, mb = B.measured(args, work, os.path.join(work, "log.txt"), 7200)
            rows.append(f"{n}\t{r}\t{sec:.2f}\t{mb:.0f}\t{'fasta_only' if a.fasta_only else 'annotated'}" + ("" if ok else "\tFAILED"))
            print(f"  {n} genomes, repeat {r}: {sec:.1f} s, {mb:.0f} MB{'' if ok else ' FAILED'}", file=sys.stderr)
    open(a.out, "w").write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
