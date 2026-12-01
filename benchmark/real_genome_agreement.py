#!/usr/bin/env python3
"""
real_genome_agreement.py - run the synteny tools on published genome pairs (no ground truth)
and measure how far they agree with each other.

Input: a tab-separated file with a header and one genome pair per row:
  set_id  ref_label  ref_fasta  ref_gff  query_label  query_fasta  query_gff
(fetch_ncbi_genomes.sh writes such a file from a list of NCBI accessions.)

  python3 real_genome_agreement.py --pairs pairs.tsv --out real \
      --tools gss,nucmer,promer,mauve,mcscanx --runner "conda run --no-capture-output -n {env}"

Every genome is first written as one sequence (contigs largest first, joined by 100 N, as the
web tool does) with a matching GFF3, so all tools work in the same coordinates.
Writes real/<set>/<tool>/..., real/coverage.tsv (per tool: status, time, memory, reference
covered, inverted fraction), real/agreement.tsv (per tool pair: fraction of positions mapped by
either tool on which both agree, same strand and query position within --tol) and
real/agreement_heatmap.png/.svg (mean over sets).
"""
import argparse, csv, hashlib, itertools, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_lib as B


def prepare(fa, gff, label, outdir):
    os.makedirs(outdir, exist_ok=True)
    recs = B.read_fasta(fa)
    if not recs:
        sys.exit(f"no sequence in {fa}")
    off = B.concat_offsets(recs)
    order = sorted(recs, key=lambda r: -len(r[1]))
    seq = ("N" * 100).join(s for _, s in order)
    pf, pg = os.path.join(outdir, f"{label}.fna"), os.path.join(outdir, f"{label}.gff3")
    with open(pf, "w") as fh:
        fh.write(f">{label}\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    seen = set()
    with open(pg, "w") as fh:
        fh.write("##gff-version 3\n")
        for g in B.read_gff_cds(gff):
            if g["seqid"] not in off or g["locus"] in seen or g["e"] - g["s"] > 100000:
                continue
            seen.add(g["locus"])
            s, e = g["s"] + off[g["seqid"]], g["e"] + off[g["seqid"]]
            fh.write(f"{label}\tprep\tCDS\t{s}\t{e}\t.\t{'+' if g['strand'] == 1 else '-'}\t0\tID={g['locus']};locus_tag={g['locus']}\n")
    return pf, pg, len(seq), len(recs), len(seen)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", required=True), ap.add_argument("--out", required=True)
    ap.add_argument("--tools", default="gss,nucmer,promer,mauve,mcscanx")
    ap.add_argument("--runner", default="conda run --no-capture-output -n {env}")
    ap.add_argument("--env-mummer", default="mummer3"), ap.add_argument("--env-mauve", default="pmauve")
    ap.add_argument("--env-mcscanx", default="mcscanx"), ap.add_argument("--node", default="node")
    ap.add_argument("--timeout", type=int, default=7200), ap.add_argument("--force", action="store_true")
    ap.add_argument("--tol", type=int, default=5000), ap.add_argument("--step", type=int, default=1000)
    a = ap.parse_args()
    tools = [t.strip() for t in a.tools.split(",") if t.strip()]
    env = B.Env(a.runner, {"mummer": a.env_mummer, "mauve": a.env_mauve, "mcscanx": a.env_mcscanx}, a.node)
    pairs = list(csv.DictReader(open(a.pairs), delimiter="\t"))
    os.makedirs(a.out, exist_ok=True)
    cov_rows, agr_rows = [], []
    for n, p in enumerate(pairs, 1):
        sid = p["set_id"]
        prep = os.path.join(a.out, sid, "prepared")
        rf, rg, rlen, rctg, rcds = prepare(p["ref_fasta"], p["ref_gff"], "ref", prep)
        qf, qg, qlen, qctg, qcds = prepare(p["query_fasta"], p["query_gff"], "query", prep)
        print(f"[{n}/{len(pairs)}] {sid}: {p['ref_label']} ({rlen:,} bp, {rctg} contigs, {rcds} CDS) vs "
              f"{p['query_label']} ({qlen:,} bp, {qctg} contigs, {qcds} CDS)", file=sys.stderr)
        # fingerprint of the prepared inputs: a cached tool result is reused only for identical inputs
        fp = hashlib.md5(b"".join(open(f, "rb").read() for f in (rf, rg, qf, qg))).hexdigest()
        blocks = {}
        for tool in tools:
            od = os.path.join(a.out, sid, tool)
            runf = os.path.join(od, "run.json")
            cached = json.load(open(runf)) if os.path.exists(runf) and not a.force else None
            if cached is not None and cached.get("input_md5") != fp:
                print(f"      {tool}: inputs changed since the last run, running again", file=sys.stderr)
                cached = None
            if cached is not None:
                run = cached
            else:
                print(f"      {tool} ...", file=sys.stderr, flush=True)
                run = B.run_tool(tool, rf, rg, qf, qg, od, env, a.timeout)
                run["input_md5"] = fp
                json.dump(run, open(runf, "w"))
                print(f"      {run['status']}, {run['seconds']:.1f} s, {len(run['blocks'])} blocks", file=sys.stderr)
            bl = [tuple(b) for b in (run.get("anchors") or run.get("blocks") or [])] if run["status"] == "ok" else []
            blocks[tool] = bl
            pm = B.predicted_map(bl, 0, a.step)
            inv = sum(1 for v in pm.values() if v[1] == -1)
            cov_rows.append({"set_id": sid, "ref": p["ref_label"], "query": p["query_label"], "tool": tool,
                             "status": run["status"], "seconds": f"{run['seconds']:.1f}", "peak_mb": f"{run['peak_mb']:.0f}",
                             "ref_covered": f"{len(pm) / (rlen / a.step):.4f}" if bl else "",
                             "inverted_fraction": f"{inv / len(pm):.4f}" if pm else "", "alignment_units": len(bl)})
        for t1, t2 in itertools.combinations(tools, 2):
            if blocks[t1] and blocks[t2]:
                agr_rows.append({"set_id": sid, "tool_1": t1, "tool_2": t2,
                                 "agreement": f"{B.agreement(blocks[t1], blocks[t2], a.step, a.tol):.4f}"})
    write(os.path.join(a.out, "coverage.tsv"), cov_rows)
    write(os.path.join(a.out, "agreement.tsv"), agr_rows)
    heatmap(tools, agr_rows, a.out)
    print(f"\nWritten: {a.out}/coverage.tsv, agreement.tsv, agreement_heatmap.png", file=sys.stderr)


def write(path, rows):
    if not rows:
        open(path, "w").close()
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t")
        w.writeheader(), w.writerows(rows)


def heatmap(tools, rows, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(tools)
    M = [[float("nan")] * n for _ in range(n)]
    for i in range(n):
        M[i][i] = 1.0
    for i, j in itertools.combinations(range(n), 2):
        v = [float(r["agreement"]) for r in rows if {r["tool_1"], r["tool_2"]} == {tools[i], tools[j]}]
        if v:
            M[i][j] = M[j][i] = sum(v) / len(v)
    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    im = ax.imshow(M, vmin=0, vmax=1, cmap="viridis")
    labels = [B.TOOL_LABEL.get(t, t) for t in tools]
    ax.set_xticks(range(n), labels, rotation=40, ha="right", fontsize=7)
    ax.set_yticks(range(n), labels, fontsize=7)
    for i in range(n):
        for j in range(n):
            if not math.isnan(M[i][j]):
                ax.text(j, i, f"{M[i][j]:.2f}", ha="center", va="center", fontsize=7, color="white" if M[i][j] < 0.6 else "black")
    fig.colorbar(im, ax=ax, label="Mean agreement")
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"agreement_heatmap.{ext}"), dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
