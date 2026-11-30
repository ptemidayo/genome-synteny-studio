#!/usr/bin/env python3
"""
simulate_genomes.py - simulated genome pairs with known rearrangements (ground truth)
for benchmarking synteny tools.

Starting from one annotated, complete chromosome (FASTA + GFF3), each simulated
"query" genome is derived from the base ("reference") by
  1. amino-acid substitutions in every CDS at a chosen divergence (no new stop codons),
     synonymous substitutions, and substitutions in intergenic DNA;
  2. inversions, translocations, deletions and inserted islands, with every breakpoint
     placed between genes so that no gene is cut.
Genes keep their locus tags, so the true partner of every gene is known.

Output, one folder per sample:
  ref.fna, ref.gff3          the base genome (unchanged)
  query.fna, query.gff3      the simulated genome
  truth_pieces.tsv           every query segment and where it comes from in the reference
  truth_blocks.tsv           collinear blocks (pieces merged across indels)
  truth_breakpoints.tsv      rearrangement breakpoints in reference coordinates
  meta.json                  parameters and realised divergence
and samples.tsv listing all samples.

Usage:
  python3 simulate_genomes.py --fasta base.fna --gff base.gff3 --out sim \
      --aa-div 0,10,20,30,40,50 --reps 3 --inversions 4 --translocations 2 \
      --deletions 3 --islands 3 --seed 1
  (--gff alone works when the GFF3 has a ##FASTA section)
"""
import argparse, json, os, random, sys

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]
AA_CODONS = {}
for cod, aa in CODON.items():
    AA_CODONS.setdefault(aa, []).append(cod)
SENSE = [aa for aa in AA_CODONS if aa != "*"]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta_text(lines):
    recs, name, buf = [], None, []
    for ln in lines:
        ln = ln.rstrip()
        if ln.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf).upper()))
            name, buf = ln[1:].split()[0], []
        elif name is not None:
            buf.append(ln.strip())
    if name is not None:
        recs.append((name, "".join(buf).upper()))
    return recs


def read_inputs(fasta, gff):
    with open(gff) as fh:
        glines = fh.read().splitlines()
    recs = []
    if "##FASTA" in glines:
        i = glines.index("##FASTA")
        recs = read_fasta_text(glines[i + 1:])
        glines = glines[:i]
    if fasta:
        with open(fasta) as fh:
            recs = read_fasta_text(fh.read().splitlines())
    if not recs:
        sys.exit("No sequence: give --fasta or a GFF3 with a ##FASTA section")
    seqid, seq = max(recs, key=lambda r: len(r[1]))
    if len(recs) > 1:
        print(f"  using the largest sequence {seqid} ({len(seq):,} bp); other sequences ignored", file=sys.stderr)
    genes = []
    for ln in glines:
        if not ln or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 9 or f[0] != seqid or f[2] != "CDS":
            continue
        attrs = dict(kv.split("=", 1) for kv in f[8].strip(";").split(";") if "=" in kv)
        s, e = int(f[3]), int(f[4])
        if (e - s + 1) % 3 or e - s < 89:
            continue
        lt = attrs.get("locus_tag") or attrs.get("ID") or f"gene{len(genes) + 1}"
        genes.append({"s": s, "e": e, "strand": 1 if f[6] == "+" else -1, "locus": lt,
                      "name": attrs.get("gene", attrs.get("Name", "")), "product": attrs.get("product", "")})
    genes.sort(key=lambda g: g["s"])
    if len(genes) < 50:
        sys.exit(f"Only {len(genes)} usable CDS found on {seqid}; check the GFF3")
    return seqid, seq, genes


def composition(seq, genes):
    """Codon usage, amino-acid frequencies and intergenic base frequencies of the base genome,
    used so that simulated relatives keep the base genome's composition (G+C, codon bias)."""
    cu = {c: 0.5 for c in CODON}
    cover = bytearray(len(seq))
    for g in genes:
        nt = seq[g["s"] - 1:g["e"]]
        if g["strand"] == -1:
            nt = rc(nt)
        for i in range(3, len(nt) - 3, 3):
            c = nt[i:i + 3]
            if c in cu:
                cu[c] += 1
        cover[g["s"] - 1:g["e"]] = b"\x01" * (g["e"] - g["s"] + 1)
    aa_w = {aa: sum(cu[c] for c in AA_CODONS[aa]) for aa in SENSE}
    nb = {b: 1 for b in "ACGT"}
    for i, ch in enumerate(seq):
        if not cover[i] and ch in nb:
            nb[ch] += 1
    return {"cu": cu, "aa": aa_w, "nt": nb}


def mutate(seq, genes, d, rng, syn_rate, ig_rate, comp=None):
    """Return mutated copy of seq: amino-acid changes at rate d per codon, synonymous changes
    at syn_rate per codon, intergenic substitutions at ig_rate per base. Codons in overlapping
    genes and start/stop codons are left alone. With comp (from composition()), new amino acids,
    codons and bases are drawn in proportion to the base genome's own frequencies; without it,
    uniformly."""
    L = len(seq)
    s = bytearray(seq.encode())
    cover = bytearray(L)
    for g in genes:
        for p in range(g["s"] - 1, g["e"]):
            cover[p] = min(2, cover[p] + 1)
    changed = total = 0
    for g in genes:
        n_cod = (g["e"] - g["s"] + 1) // 3
        for c in range(1, n_cod - 1):
            if g["strand"] == 1:
                p0 = g["s"] - 1 + 3 * c
                pos = [p0, p0 + 1, p0 + 2]
            else:
                p0 = g["e"] - 1 - 3 * c
                pos = [p0, p0 - 1, p0 - 2]
            if any(cover[p] > 1 for p in pos):
                continue
            cod = bytes(s[p] for p in pos).decode()
            if g["strand"] == -1:
                cod = cod.translate(COMP)
            aa = CODON.get(cod)
            if aa is None or aa == "*":
                continue
            total += 1
            r = rng.random()
            if r < d:
                others = [a for a in SENSE if a != aa]
                naa = rng.choices(others, [comp["aa"][a] for a in others])[0] if comp else rng.choice(others)
                cods = AA_CODONS[naa]
                new = rng.choices(cods, [comp["cu"][c] for c in cods])[0] if comp else rng.choice(cods)
                changed += 1
            elif r < d + syn_rate and len(AA_CODONS[aa]) > 1:
                if comp:   # F81-like: draw from all synonymous codons by usage, so codon bias is stationary
                    cods = AA_CODONS[aa]
                    new = rng.choices(cods, [comp["cu"][c] for c in cods])[0]
                    if new == cod:
                        continue
                else:
                    new = rng.choice([x for x in AA_CODONS[aa] if x != cod])
            else:
                continue
            if g["strand"] == -1:
                new = new.translate(COMP)
            for p, b in zip(pos, new):
                s[p] = ord(b)
    if ig_rate > 0:
        for p in range(L):
            if not cover[p] and rng.random() < ig_rate:
                if comp:   # F81: new base drawn from the intergenic composition (may equal the old one)
                    s[p] = ord(rng.choices("ACGT", [comp["nt"][b] for b in "ACGT"])[0])
                else:
                    s[p] = ord(rng.choice([b for b in "ACGT" if b != chr(s[p])]))
    return s.decode(), (changed / total if total else 0.0)


class Genome:
    """Query genome as a list of pieces: [kind, ref_start, ref_end, strand, seq_or_None] (0-based, half-open)."""

    def __init__(self, L, safe):
        self.p = [["ref", 0, L, 1, None]]
        self.safe = safe

    def length(self):
        return sum(x[2] - x[1] for x in self.p)

    def _snap(self, x):
        L = len(self.safe)
        for d in range(0, 20000):
            for y in (x - d, x + d):
                if 0 < y < L and self.safe[y]:
                    return y
        return x

    def cut(self, qpos):
        """Split so that a piece boundary falls at (about) query position qpos, moved to the
        nearest intergenic position. Returns the index of the piece that starts there."""
        off = 0
        for i, pc in enumerate(self.p):
            ln = pc[2] - pc[1]
            if qpos < off + ln:
                k = qpos - off
                if k == 0:
                    return i
                if pc[0] == "ref":
                    r = pc[1] + k if pc[3] == 1 else pc[2] - k
                    r = self._snap(r)
                    if not (pc[1] < r < pc[2]):
                        return i if r <= pc[1] else i + 1
                    if pc[3] == 1:
                        a, b = [pc[0], pc[1], r, 1, None], [pc[0], r, pc[2], 1, None]
                    else:
                        a, b = [pc[0], r, pc[2], -1, None], [pc[0], pc[1], r, -1, None]
                else:
                    a = ["ins", 0, k, pc[3], pc[4][:k]]
                    b = ["ins", 0, ln - k, pc[3], pc[4][k:]]
                self.p[i:i + 1] = [a, b]
                return i + 1
            off += ln
        return len(self.p)

    def span(self, a, ln):
        L = self.length()
        a = max(1, min(a, L - ln - 1))
        i = self.cut(a)
        j = self.cut(a + ln)
        return i, j


def build_seq(G, ref):
    out = []
    for kind, rs, re_, st, sq in G.p:
        frag = ref[rs:re_] if kind == "ref" else sq
        out.append(frag if st == 1 else rc(frag))
    return "".join(out)


def random_island(n, gc, rng):
    return "".join("GC"[rng.random() < 0.5] if rng.random() < gc else "AT"[rng.random() < 0.5] for _ in range(n))


def truth_tables(G, L, maxdel):
    pieces, q = [], 0
    for kind, rs, re_, st, _ in G.p:
        ln = re_ - rs
        pieces.append((q, q + ln, kind, rs if kind == "ref" else -1, re_ if kind == "ref" else -1, st))
        q += ln
    blocks = []
    for qs, qe, kind, rs, re_, st in pieces:
        if kind != "ref":
            continue
        b = blocks[-1] if blocks else None
        if b and b["strand"] == st and (
            (st == 1 and 0 <= rs - b["re"] <= maxdel) or (st == -1 and 0 <= b["rs"] - re_ <= maxdel)):
            b["rs"], b["re"] = min(b["rs"], rs), max(b["re"], re_)
            b["qe"] = qe
            b["pieces"].append((qs, qe, rs, re_))
        else:
            blocks.append({"rs": rs, "re": re_, "qs": qs, "qe": qe, "strand": st, "pieces": [(qs, qe, rs, re_)]})
    bps = sorted({x for b in blocks for x in (b["rs"], b["re"]) if 0 < x < L})
    return pieces, blocks, bps


def write_gff(path, seqid, genes, L):
    with open(path, "w") as fh:
        fh.write(f"##gff-version 3\n##sequence-region {seqid} 1 {L}\n")
        for g in genes:
            st = "+" if g["strand"] == 1 else "-"
            attrs = f"ID={g['locus']};locus_tag={g['locus']}"
            if g["name"]:
                attrs += f";gene={g['name']}"
            if g["product"]:
                attrs += ";product=" + g["product"].replace(";", ",")
            fh.write(f"{seqid}\tsim\tCDS\t{g['s']}\t{g['e']}\t.\t{st}\t0\t{attrs}\n")


def write_fasta(path, name, seq):
    with open(path, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i:i + 80] + "\n")


def map_genes(G, genes):
    """Carry genes into query coordinates (1-based); genes in deleted DNA are dropped."""
    out, q = [], 0
    for kind, rs, re_, st, _ in G.p:
        if kind == "ref":
            for g in genes:
                if g["s"] - 1 >= rs and g["e"] <= re_:
                    if st == 1:
                        ns, ne = q + (g["s"] - 1 - rs) + 1, q + (g["e"] - rs)
                    else:
                        ns, ne = q + (re_ - g["e"]) + 1, q + (re_ - g["s"] + 1)
                    out.append(dict(g, s=ns, e=ne, strand=g["strand"] * st))
        q += re_ - rs
    out.sort(key=lambda g: g["s"])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta"), ap.add_argument("--gff", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name", default="base", help="label for this base genome")
    ap.add_argument("--aa-div", default="0,10,20,30,40,50", help="amino-acid divergence levels, %% of codons changed")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--inversions", type=int, default=4)
    ap.add_argument("--translocations", type=int, default=2)
    ap.add_argument("--deletions", type=int, default=3)
    ap.add_argument("--islands", type=int, default=3)
    ap.add_argument("--inv-len", default="5000,300000", help="min,max inversion/translocation length (bp)")
    ap.add_argument("--del-len", default="5000,40000")
    ap.add_argument("--isl-len", default="10000,60000")
    ap.add_argument("--syn-factor", type=float, default=1.5, help="synonymous change rate = factor x aa divergence (max 0.6)")
    ap.add_argument("--ig-factor", type=float, default=1.0, help="intergenic substitution rate = factor x aa divergence (max 0.45)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--uniform", action="store_true",
                    help="draw new amino acids, codons and bases uniformly (version 1.1 behaviour) instead of "
                         "from the base genome's own composition")
    a = ap.parse_args()

    seqid, ref, genes = read_inputs(a.fasta, a.gff)
    comp = composition(ref, genes)
    L = len(ref)
    gc = (ref.count("G") + ref.count("C")) / L
    safe = bytearray(b"\x01" * L)
    for g in genes:
        for p in range(max(0, g["s"] - 2), min(L, g["e"] + 1)):
            safe[p] = 0
    os.makedirs(a.out, exist_ok=True)
    il, ih = map(int, a.inv_len.split(","))
    dl, dh = map(int, a.del_len.split(","))
    sl, sh = map(int, a.isl_len.split(","))
    maxdel = dh + 1000
    rows = []
    levels = [float(x) for x in a.aa_div.split(",")]
    print(f"Base {a.name}: {L:,} bp, {len(genes)} CDS, G+C {100 * gc:.1f}%", file=sys.stderr)
    for d in levels:
        for rep in range(1, a.reps + 1):
            sid = f"{a.name}_aa{int(round(d)):02d}_r{rep}"
            if os.path.exists(os.path.join(a.out, sid, "meta.json")):
                print(f"  {sid}: exists, skipped", file=sys.stderr)
                continue
            rng = random.Random(f"{a.seed}-{a.name}-{d}-{rep}")
            mut, real = mutate(ref, genes, d / 100, rng, min(0.6, a.syn_factor * d / 100), min(0.45, a.ig_factor * d / 100),
                               None if a.uniform else comp)
            G = Genome(L, safe)
            ops = ["inv"] * a.inversions + ["tra"] * a.translocations + ["del"] * a.deletions + ["isl"] * a.islands
            rng.shuffle(ops)
            log = []
            for op in ops:
                Lq = G.length()
                if op == "inv":
                    ln = int(rng.uniform(il, ih))
                    i, j = G.span(rng.randrange(1, Lq), ln)
                    seg = [[k, s1, e1, -st, sq] for k, s1, e1, st, sq in G.p[i:j]][::-1]
                    G.p[i:j] = seg
                elif op == "tra":
                    ln = int(rng.uniform(il, min(ih, Lq // 10)))
                    i, j = G.span(rng.randrange(1, Lq), ln)
                    seg = G.p[i:j]
                    del G.p[i:j]
                    k = G.cut(rng.randrange(1, G.length()))
                    G.p[k:k] = seg
                elif op == "del":
                    ln = int(rng.uniform(dl, dh))
                    i, j = G.span(rng.randrange(1, Lq), ln)
                    del G.p[i:j]
                elif op == "isl":
                    ln = int(rng.uniform(sl, sh))
                    k = G.cut(rng.randrange(1, Lq))
                    G.p[k:k] = [["ins", 0, ln, 1, random_island(ln, gc, rng)]]
                log.append(op)
            qseq = build_seq(G, mut)
            pieces, blocks, bps = truth_tables(G, L, maxdel)
            qgenes = map_genes(G, genes)
            od = os.path.join(a.out, sid)
            os.makedirs(od, exist_ok=True)
            write_fasta(os.path.join(od, "ref.fna"), "ref", ref)
            write_gff(os.path.join(od, "ref.gff3"), "ref", genes, L)
            write_fasta(os.path.join(od, "query.fna"), "query", qseq)
            write_gff(os.path.join(od, "query.gff3"), "query", qgenes, len(qseq))
            with open(os.path.join(od, "truth_pieces.tsv"), "w") as fh:
                fh.write("query_start\tquery_end\tkind\tref_start\tref_end\tstrand\n")
                for qs, qe, kind, rs, re_, st in pieces:
                    fh.write(f"{qs}\t{qe}\t{kind}\t{rs}\t{re_}\t{st}\n")
            with open(os.path.join(od, "truth_blocks.tsv"), "w") as fh:
                fh.write("ref_start\tref_end\tquery_start\tquery_end\tstrand\n")
                for bl in blocks:
                    fh.write(f"{bl['rs']}\t{bl['re']}\t{bl['qs']}\t{bl['qe']}\t{bl['strand']}\n")
            with open(os.path.join(od, "truth_breakpoints.tsv"), "w") as fh:
                fh.write("ref_position\n" + "".join(f"{x}\n" for x in bps))
            inv_bp = sum(bl["re"] - bl["rs"] for bl in blocks if bl["strand"] == -1)
            meta = {"sample": sid, "base": a.name, "aa_div_target": d, "aa_div_realised": round(100 * real, 2),
                    "ref_len": L, "query_len": len(qseq), "query_gc": round(100 * (qseq.count("G") + qseq.count("C")) / len(qseq), 2),
                    "composition": "uniform" if a.uniform else "base genome", "ref_cds": len(genes), "query_cds": len(qgenes),
                    "ops": log, "truth_blocks": len(blocks), "truth_breakpoints": len(bps),
                    "inverted_bp": inv_bp, "seed": a.seed}
            json.dump(meta, open(os.path.join(od, "meta.json"), "w"), indent=1)
            rows.append(meta)
            print(f"  {sid}: aa divergence {meta['aa_div_realised']}%, {len(blocks)} truth blocks, "
                  f"{len(bps)} breakpoints, {len(qgenes)} CDS", file=sys.stderr)
    # samples.tsv lists every sample in the output folder (rebuilt from the meta.json files)
    allm = []
    for d in sorted(os.listdir(a.out)):
        mf = os.path.join(a.out, d, "meta.json")
        if os.path.exists(mf):
            allm.append(json.load(open(mf)))
    with open(os.path.join(a.out, "samples.tsv"), "w") as fh:
        fh.write("sample\tbase\taa_div_target\taa_div_realised\ttruth_breakpoints\n")
        for m in allm:
            fh.write(f"{m['sample']}\t{m['base']}\t{m['aa_div_target']}\t{m['aa_div_realised']}\t{m['truth_breakpoints']}\n")


if __name__ == "__main__":
    main()
