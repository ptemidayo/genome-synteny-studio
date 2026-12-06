"""
bench_lib.py - shared code for the Genome Synteny Studio benchmark:
running each tool, converting its output to one block format, and scoring.

Common block format (one list of tuples per tool run, 1-based inclusive coordinates):
    (ref_start, ref_end, query_start, query_end, strand)   strand = +1 or -1
"""
import json, os, re, shlex, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

TOOLS = ["gss", "gss_fasta", "nucmer", "promer", "mauve", "mcscanx", "mcscanx_sens"]
TOOL_LABEL = {"gss": "Genome Synteny Studio", "gss_fasta": "Genome Synteny Studio (FASTA only)",
              "nucmer": "MUMmer nucmer", "promer": "MUMmer promer", "mauve": "progressiveMauve",
              "mcscanx": "MCScanX", "mcscanx_sens": "MCScanX (DIAMOND --more-sensitive)"}

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


# ----------------------------------------------------------------------------- environment
class Env:
    """How to call each tool. `runner` is a prefix template with {env}, e.g.
    'conda run --no-capture-output -n {env}' or 'micromamba run -n {env}'; empty = tools on PATH."""

    def __init__(self, runner="conda run --no-capture-output -n {env}", envs=None, node="node"):
        self.runner = runner
        self.envs = {"mummer": "mummer3", "mauve": "pmauve", "mcscanx": "mcscanx"}
        self.envs.update(envs or {})
        self.node = node

    def cmd(self, env_key, args):
        pre = shlex.split(self.runner.format(env=self.envs[env_key])) if self.runner and env_key else []
        return pre + args


def measured(cmd, cwd, log, timeout):
    """Run cmd, return (ok, seconds, peak_rss_mb). Peak memory is measured in a helper process
    so that it covers this command (and its children) only."""
    helper = ("import json,resource,subprocess,sys,time;t=time.time();"
              "r=subprocess.run(json.loads(sys.argv[1]),cwd=sys.argv[2],stdout=open(sys.argv[3],'a'),stderr=subprocess.STDOUT,timeout=float(sys.argv[4]));"
              "u=resource.getrusage(resource.RUSAGE_CHILDREN);"
              "print(json.dumps({'rc':r.returncode,'s':time.time()-t,'kb':u.ru_maxrss}))")
    try:
        p = subprocess.run([sys.executable, "-c", helper, json.dumps(cmd), cwd, log, str(timeout)],
                           capture_output=True, text=True, timeout=timeout + 60)
        res = json.loads(p.stdout.strip().splitlines()[-1])
        return res["rc"] == 0, res["s"], res["kb"] / 1024
    except Exception as e:  # timeout or crash of the helper
        with open(log, "a") as fh:
            fh.write(f"\n[benchmark] {type(e).__name__}: {e}\n")
        return False, float(timeout), 0.0


# ----------------------------------------------------------------------------- genome files
def read_fasta(path):
    recs, name, buf = [], None, []
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip()
            if ln.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf).upper()))
                name, buf = ln[1:].split()[0], []
            else:
                buf.append(ln.strip())
    if name is not None:
        recs.append((name, "".join(buf).upper()))
    return recs


def read_gff_cds(path):
    out = []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("##FASTA"):
                break
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].strip(";").split(";") if "=" in kv)
            out.append({"seqid": f[0], "s": int(f[3]), "e": int(f[4]), "strand": 1 if f[6] == "+" else -1,
                        "locus": attrs.get("locus_tag") or attrs.get("ID") or f"cds{len(out) + 1}"})
    return out


def concat_offsets(recs):
    """Contigs concatenated largest first with 100-N spacers, as Genome Synteny Studio does."""
    order = sorted(recs, key=lambda r: -len(r[1]))
    off, pos = {}, 0
    for name, seq in order:
        off[name] = pos
        pos += len(seq) + 100
    return off


def translate(nt):
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3)).rstrip("*")


# ----------------------------------------------------------------------------- tool runners
def run_tool(tool, ref_fa, ref_gff, q_fa, q_gff, outdir, env, timeout=7200):
    """Run one tool on one genome pair; returns dict(status, seconds, peak_mb, blocks, pairs)."""
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "tool.log")
    open(log, "w").close()
    ref_fa, ref_gff, q_fa, q_gff = map(lambda p: os.path.abspath(p) if p else p, (ref_fa, ref_gff, q_fa, q_gff))
    res = {"tool": tool, "status": "failed", "seconds": 0.0, "peak_mb": 0.0, "blocks": [], "pairs": None, "anchors": None}
    try:
        if tool in ("gss", "gss_fasta"):
            args = [env.node, os.path.join(REPO, "cli", "gss_cli.js"), "--out", "gss_out", "--no-rotate",
                    "--genome", "ref", ref_fa] + ([ref_gff] if tool == "gss" else []) + \
                   ["--genome", "query", q_fa] + ([q_gff] if tool == "gss" else [])
            ok, s, mb = measured(args, outdir, log, timeout)
            res.update(seconds=s, peak_mb=mb)
            if ok:
                res["blocks"] = parse_gss(os.path.join(outdir, "gss_out", "blocks.tsv"))
                res["anchors"] = parse_gss_anchors(os.path.join(outdir, "gss_out", "anchors.tsv"))
                # gene-partner accuracy needs shared locus tags, i.e. annotated input
                res["pairs"] = parse_gss_pairs(os.path.join(outdir, "gss_out", "partners.tsv")) if tool == "gss" else None
                res["status"] = "ok"
        elif tool in ("nucmer", "promer"):
            ok, s, mb = measured(env.cmd("mummer", [tool, "--prefix=aln", ref_fa, q_fa]), outdir, log, timeout)
            s_tot, mb_max = s, mb
            if ok:
                with open(os.path.join(outdir, "aln.filtered.delta"), "w") as fh:
                    subprocess.run(env.cmd("mummer", ["delta-filter", "-r", "-q", "aln.delta"]), cwd=outdir, stdout=fh, check=True)
                with open(os.path.join(outdir, "aln.coords"), "w") as fh:
                    subprocess.run(env.cmd("mummer", ["show-coords", "-THrcl", "aln.filtered.delta"]), cwd=outdir, stdout=fh, check=True)
                res["blocks"] = parse_mummer(os.path.join(outdir, "aln.coords"))
                res["status"] = "ok"
            res.update(seconds=s_tot, peak_mb=mb_max)
        elif tool == "mauve":
            ok, s, mb = measured(env.cmd("mauve", ["progressiveMauve", "--output=aln.xmfa", "--backbone-output=aln.backbone",
                                                    ref_fa, q_fa]), outdir, log, timeout)
            res.update(seconds=s, peak_mb=mb)
            bb = os.path.join(outdir, "aln.backbone")
            if ok and os.path.exists(bb):
                res["blocks"] = parse_mauve_backbone(bb)
                res["status"] = "ok"
        elif tool == "mcscanx":
            res.update(run_mcscanx(ref_fa, ref_gff, q_fa, q_gff, outdir, env, log, timeout))
        elif tool == "mcscanx_sens":
            res.update(run_mcscanx(ref_fa, ref_gff, q_fa, q_gff, outdir, env, log, timeout, sensitivity="--more-sensitive"))
        else:
            raise ValueError(tool)
    except Exception as e:
        with open(log, "a") as fh:
            fh.write(f"\n[benchmark] {type(e).__name__}: {e}\n")
        res["status"] = "failed"
    if res["status"] == "ok" and not res["blocks"]:
        res["status"] = "no_blocks"
    json.dump(res, open(os.path.join(outdir, "run.json"), "w"))
    return res


def run_mcscanx(ref_fa, ref_gff, q_fa, q_gff, outdir, env, log, timeout, sensitivity=None):
    """Proteins from FASTA+GFF3, DIAMOND all-against-all (top 5 hits, e<=1e-10), then MCScanX defaults.
    sensitivity: None = DIAMOND default mode; or a DIAMOND mode flag such as "--more-sensitive"."""
    res = {"status": "failed", "seconds": 0.0, "peak_mb": 0.0, "blocks": [], "pairs": None}
    genes = {}
    prot = []
    gff = []
    for tag, chrom, fa, gf in (("R", "aa1", ref_fa, ref_gff), ("Q", "bb1", q_fa, q_gff)):
        recs = read_fasta(fa)
        seqs = dict(recs)
        off = concat_offsets(recs)
        for g in read_gff_cds(gf):
            if g["seqid"] not in seqs:
                continue
            nt = seqs[g["seqid"]][g["s"] - 1:g["e"]]
            if g["strand"] == -1:
                nt = rc(nt)
            name = f"{tag}_{g['locus']}"
            s, e = g["s"] + off[g["seqid"]], g["e"] + off[g["seqid"]]
            genes[name] = (s, e)
            prot.append(f">{name}\n{translate(nt)}\n")
            gff.append(f"{chrom}\t{name}\t{s}\t{e}\n")
    open(os.path.join(outdir, "prot.faa"), "w").write("".join(prot))
    open(os.path.join(outdir, "mcs.gff"), "w").write("".join(gff))
    t0 = time.time()
    steps = [
        env.cmd("mcscanx", ["diamond", "makedb", "--in", "prot.faa", "-d", "prot", "--quiet"]),
        env.cmd("mcscanx", ["diamond", "blastp", "-q", "prot.faa", "-d", "prot", "-o", "mcs.blast", "--outfmt", "6",
                            "--max-target-seqs", "5", "--evalue", "1e-10", "--quiet", "--threads", "1"]
                            + ([sensitivity] if sensitivity else [])),
        env.cmd("mcscanx", ["MCScanX", "mcs"]),
    ]
    secs = mb_max = 0.0
    for c in steps:
        ok, s, mb = measured(c, outdir, log, timeout)
        secs += s
        mb_max = max(mb_max, mb)
        if not ok:
            res.update(seconds=secs, peak_mb=mb_max)
            return res
    res.update(seconds=secs, peak_mb=mb_max)
    col = os.path.join(outdir, "mcs.collinearity")
    if os.path.exists(col):
        res["blocks"], res["pairs"], res["anchors"] = parse_mcscanx(col, genes)
        res["status"] = "ok"
    return res


# ----------------------------------------------------------------------------- parsers
def parse_gss(path):
    out = []
    with open(path) as fh:
        next(fh)
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            out.append((int(f[2]), int(f[3]), int(f[5]), int(f[6]), 1 if f[7] == "+" else -1))
    return out


def parse_gss_anchors(path, syntenic_only=True):
    """Gene pairs as small blocks (used for the mapping metrics)."""
    out = []
    with open(path) as fh:
        next(fh)
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if syntenic_only and f[9] != "yes":
                continue
            out.append((int(f[2]), int(f[3]), int(f[5]), int(f[6]), 1 if f[7] == "+" else -1))
    return out


def parse_gss_pairs(path):
    pairs = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        qi = head.index([h for h in head if h.endswith(":locus_tag")][0])
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if f[qi]:
                pairs.append((f[0], f[qi]))
    return pairs


def parse_mummer(path):
    out = []
    with open(path) as fh:
        for ln in fh:
            f = ln.split("\t")
            if len(f) < 4 or not f[0].strip().isdigit():
                continue
            s1, e1, s2, e2 = map(int, f[:4])
            strand = 1 if (s1 <= e1) == (s2 <= e2) else -1     # promer may reverse both coordinates
            out.append((min(s1, e1), max(s1, e1), min(s2, e2), max(s2, e2), strand))
    return out


def parse_mauve_backbone(path):
    out = []
    with open(path) as fh:
        next(fh)
        for ln in fh:
            f = [int(x) for x in ln.split()[:4]]
            if 0 in f:
                continue
            strand = 1 if (f[0] > 0) == (f[2] > 0) else -1
            out.append((abs(f[0]), abs(f[1]), abs(f[2]), abs(f[3]), strand))
    return out


def parse_mcscanx(path, genes):
    blocks, pairs, anchors, cur, cur_strand = [], [], [], [], 1

    def close():
        if cur:
            rs = [genes[a] for a, b in cur]
            qs = [genes[b] for a, b in cur]
            blocks.append((min(x[0] for x in rs), max(x[1] for x in rs), min(x[0] for x in qs), max(x[1] for x in qs), cur_strand))

    with open(path) as fh:
        for ln in fh:
            if ln.startswith("## Alignment"):
                close()
                cur = []
                m = re.search(r"(\S+)&(\S+)\s+(plus|minus)", ln)
                cur_strand = 1 if not m or m.group(3) == "plus" else -1
            elif ln.startswith("#") or not ln.strip():
                continue
            else:
                f = ln.split("\t")
                if len(f) < 3:
                    continue
                a, b = f[1].strip(), f[2].strip()
                if a.startswith("Q_") and b.startswith("R_"):
                    a, b = b, a
                if a.startswith("R_") and b.startswith("Q_") and a in genes and b in genes:
                    cur.append((a, b))
                    pairs.append((a[2:], b[2:]))
                    anchors.append((genes[a][0], genes[a][1], genes[b][0], genes[b][1], cur_strand))
    close()
    return blocks, pairs, anchors


# ----------------------------------------------------------------------------- truth
def load_truth(sample_dir):
    pieces = []
    with open(os.path.join(sample_dir, "truth_pieces.tsv")) as fh:
        next(fh)
        for ln in fh:
            qs, qe, kind, rs, re_, st = ln.rstrip("\n").split("\t")
            if kind == "ref":
                pieces.append((int(rs), int(re_), int(qs), int(qe), int(st)))
    blocks = []
    with open(os.path.join(sample_dir, "truth_blocks.tsv")) as fh:
        next(fh)
        for ln in fh:
            rs, re_, qs, qe, st = map(int, ln.split())
            blocks.append((rs, re_, qs, qe, st))
    with open(os.path.join(sample_dir, "truth_breakpoints.tsv")) as fh:
        next(fh)
        bps = [int(x) for x in fh.read().split()]
    meta = json.load(open(os.path.join(sample_dir, "meta.json")))
    return {"pieces": pieces, "blocks": blocks, "bps": bps, "meta": meta, "dir": sample_dir}


def truth_map(pieces, step):
    """{ref position (0-based, multiples of step): (query position, strand)} from truth pieces."""
    m = {}
    for rs, re_, qs, qe, st in pieces:
        p = ((rs + step - 1) // step) * step
        while p < re_:
            m[p] = (qs + (p - rs) if st == 1 else qe - 1 - (p - rs), st)
            p += step
    return m


# ----------------------------------------------------------------------------- scoring
def predicted_map(blocks, L, step, min_len=0):
    """Map sampled ref positions through predicted blocks (longest covering block wins)."""
    best = {}
    for rs, re_, qs, qe, st in blocks:
        rlen = re_ - rs + 1
        if rlen < max(1, min_len):
            continue
        ratio = (qe - qs + 1) / rlen
        p = ((rs - 1 + step - 1) // step) * step
        while p <= re_ - 1:
            off = (p - (rs - 1)) * ratio
            q = (qs - 1) + off if st == 1 else (qe - 1) - off
            if p not in best or rlen > best[p][2]:
                best[p] = (q, st, rlen)
            p += step
    return best


def merge_blocks(blocks, max_gap, overlap=2000, min_len=5000):
    """Join consecutive collinear blocks (same strand, query continuing in the same direction),
    then drop blocks shorter than min_len and blocks contained in a larger one."""
    bl = sorted(blocks, key=lambda b: (b[0], -b[1]))
    out = []
    for b in bl:
        if out:
            a = out[-1]
            if a[4] == b[4] and b[0] - a[1] <= max_gap and b[0] >= a[0]:
                if b[4] == 1:
                    cont = -overlap <= b[2] - a[3] <= max_gap
                else:
                    cont = -overlap <= a[2] - b[3] <= max_gap
                if cont:
                    out[-1] = (a[0], max(a[1], b[1]), min(a[2], b[2]), max(a[3], b[3]), a[4])
                    continue
        out.append(b)
    out = [b for b in out if b[1] - b[0] + 1 >= min_len]
    keep = []
    for b in sorted(out, key=lambda b: -(b[1] - b[0])):
        if not any(k[0] <= b[0] and b[1] <= k[1] for k in keep):
            keep.append(b)
    return sorted(keep)


def cluster(points, tol):
    """Collapse sorted positions lying within tol of each other into their mean."""
    out, grp = [], []
    for x in sorted(points):
        if grp and x - grp[-1] > tol:
            out.append(sum(grp) / len(grp))
            grp = []
        grp.append(x)
    if grp:
        out.append(sum(grp) / len(grp))
    return out


def match_points(truth, pred, tol):
    """Greedy one-to-one matching of breakpoints within tol bp."""
    pairs = sorted((abs(t - p), i, j) for i, t in enumerate(truth) for j, p in enumerate(pred) if abs(t - p) <= tol)
    ut, up, n = set(), set(), 0
    for d, i, j in pairs:
        if i not in ut and j not in up:
            ut.add(i), up.add(j)
            n += 1
    return n


def score_sample(truth, blocks, pairs, tol=5000, step=1000, max_gap=100000, min_block=5000, anchors=None):
    """Breakpoints come from the tool's blocks. The mapping metrics use the finest alignment
    units the tool reports: alignments (MUMmer), backbone segments (Mauve), or gene pairs
    (Genome Synteny Studio, MCScanX), so that blocks spanning an indel are not penalised."""
    L = truth["meta"]["ref_len"]
    tm_all = truth_map(truth["pieces"], step)
    # mapping is scored on protein-coding positions, which every tool can align (gene-based
    # tools cannot map intergenic DNA by design)
    coding = bytearray(L + 1)
    for g in read_gff_cds(os.path.join(truth["dir"], "ref.gff3")):
        coding[g["s"] - 1:g["e"]] = b"\x01" * (g["e"] - g["s"] + 1)
    tm = {p: v for p, v in tm_all.items() if coding[p]}
    pm = predicted_map(anchors if anchors else blocks, L, step)
    correct = wrong = 0
    for p, (q, st) in tm.items():
        if p in pm:
            pq, pst, _ = pm[p]
            if pst == st and abs(pq - q) <= tol:
                correct += 1
            else:
                wrong += 1
    covered = sum(1 for p in pm if coding[p])
    merged = merge_blocks(blocks, max_gap=max_gap, min_len=min_block)
    # a breakpoint is seen as the end of one block and the start of the next (a few hundred bp
    # apart for gene-based tools), so positions closer than tol are counted as one breakpoint
    pred_bps = cluster(sorted({x for b in merged for x in (b[0] - 1, b[1]) if tol < x < L - tol}), tol)
    true_bps = cluster([x for x in truth["bps"] if tol < x < L - tol], tol)
    m = match_points(true_bps, pred_bps, tol)
    rec = m / len(true_bps) if true_bps else float("nan")
    prec = m / len(pred_bps) if pred_bps else (1.0 if not true_bps else 0.0)
    f1 = 2 * rec * prec / (rec + prec) if rec + prec > 0 else 0.0
    # inversions: truth inverted blocks >= min_block, detected when >= 50% of their positions map correctly
    inv_t = [b for b in truth["blocks"] if b[4] == -1 and b[1] - b[0] >= min_block]
    det = 0
    for rs, re_, *_ in inv_t:
        ps = [p for p in tm if rs <= p < re_]
        ok = sum(1 for p in ps if p in pm and pm[p][1] == -1 and abs(pm[p][0] - tm[p][0]) <= tol)
        if ps and ok >= 0.5 * len(ps):
            det += 1
    inv_pred = [b for b in merged if b[4] == -1]
    inv_ok = 0
    for b in inv_pred:
        ps = [p for p in range(((b[0] - 1 + step - 1) // step) * step, b[1], step) if p in tm]
        if ps and sum(1 for p in ps if tm[p][1] == -1) >= 0.5 * len(ps):
            inv_ok += 1
    out = {"mapping_sensitivity": correct / len(tm) if tm else float("nan"),
           "mapping_error": wrong / (correct + wrong) if correct + wrong else 0.0,
           "ref_covered": covered / max(1, sum(1 for p in range(0, L, step) if coding[p])),
           "bp_recall": rec, "bp_precision": prec, "bp_f1": f1, "true_breakpoints": len(true_bps),
           "pred_breakpoints": len(pred_bps), "inv_recall": det / len(inv_t) if inv_t else float("nan"),
           "inv_precision": inv_ok / len(inv_pred) if inv_pred else float("nan"), "raw_blocks": len(blocks),
           "merged_blocks": len(merged)}
    if pairs is not None:
        n_ok = sum(1 for a, b in pairs if a == b)
        qtags = set()
        qg = os.path.join(truth["dir"], "query.gff3")
        rg = os.path.join(truth["dir"], "ref.gff3")
        rtags = {g["locus"] for g in read_gff_cds(rg)}
        qtags = {g["locus"] for g in read_gff_cds(qg)}
        possible = len(rtags & qtags)
        out["partner_precision"] = n_ok / len(pairs) if pairs else float("nan")
        out["partner_recall"] = n_ok / possible if possible else float("nan")
    return out


def agreement(blocks_a, blocks_b, step=1000, tol=5000):
    """Fraction of reference positions mapped by either tool on which both agree (same strand,
    query position within tol)."""
    a = predicted_map(blocks_a, 0, step)
    b = predicted_map(blocks_b, 0, step)
    union = set(a) | set(b)
    if not union:
        return float("nan")
    both = sum(1 for p in set(a) & set(b) if a[p][1] == b[p][1] and abs(a[p][0] - b[p][0]) <= tol)
    return both / len(union)
