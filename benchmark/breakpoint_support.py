#!/usr/bin/env python3
"""
breakpoint_support.py - are the rearrangements between two genomes real, or joins in the assembly?

For each junction between consecutive collinear blocks in the QUERY genome (from a gss_cli
blocks.tsv run with --no-rotate, so coordinates are those of the deposited sequence), this script
reports, from short reads mapped to the query genome:
  - the lowest number of read pairs spanning any point of the junction (the gap between the two
    blocks, scanned every 50 bp; one mate before the point, the other after it, properly paired),
  - the lowest read depth across the junction,
and compares them with the same measures at random control positions of the same genome.
A junction that no read pair spans, where depth falls to ~0, or that sits on a run of N, is
probably a join made during scaffolding, not a rearrangement of the chromosome.

  python3 breakpoint_support.py --blocks as_deposited/blocks.tsv --query kdesi \
      --fasta kdesi.fna --bam kdesi_reads.bam [--ref-genome Bd5] [--controls 200] > junctions.tsv

Needs samtools on PATH. Make the BAM with, e.g.:
  minimap2 -ax sr -t 4 kdesi.fna R1.fastq.gz R2.fastq.gz | samtools sort -o kdesi_reads.bam
  samtools index kdesi_reads.bam
"""
import argparse, csv, random, re, statistics, subprocess, sys


def read_fasta(path):
    seqs, cur = {}, None
    for line in open(path):
        if line.startswith(">"):
            cur = line[1:].split()[0]; seqs[cur] = []
        elif cur:
            seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def depth_min(bam, chrom, a, b):
    out = subprocess.run(["samtools", "depth", "-a", "-r", f"{chrom}:{a}-{b}", bam], capture_output=True, text=True, check=True).stdout
    d = [int(l.split("\t")[2]) for l in out.splitlines() if l]
    return min(d) if d else 0


def spanning_pairs(bam, chrom, left, right, max_insert, step=50):
    """Lowest number of properly paired fragments spanning any point between left and right
    (a scaffolding join is a single point somewhere in the gap between two blocks)."""
    a = max(1, left - max_insert)
    out = subprocess.run(["samtools", "view", "-f", "0x2", "-F", "0x904", bam, f"{chrom}:{a}-{right}"],
                         capture_output=True, text=True, check=True).stdout
    frags = []
    for l in out.splitlines():
        f = l.split("\t")
        pos, tlen = int(f[3]), int(f[8])
        if tlen > 0:
            frags.append((pos, pos + tlen - 1))
    pts = list(range(left, right + 1, step)) or [left]
    return min(sum(1 for s_, e_ in frags if s_ < x and e_ > x + 1) for x in pts)


ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--blocks", required=True), ap.add_argument("--query", required=True, help="query genome label in blocks.tsv")
ap.add_argument("--ref-genome", help="reference label (default: any)")
ap.add_argument("--fasta", required=True), ap.add_argument("--bam", required=True)
ap.add_argument("--min-gap", type=int, default=0, help="report junctions whose blocks are at least this far apart in the reference (bp)")
ap.add_argument("--max-insert", type=int, default=1000), ap.add_argument("--controls", type=int, default=200)
ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()

seqs = read_fasta(a.fasta)
chrom = max(seqs, key=lambda k: len(seqs[k])); S = seqs[chrom]; L = len(S)
bl = [b for b in csv.DictReader(open(a.blocks), delimiter="\t")
      if b["query_genome"] == a.query and (not a.ref_genome or b["ref_genome"] == a.ref_genome)]
bl.sort(key=lambda b: min(int(b["query_start"]), int(b["query_end"])))
nruns = [(m.start() + 1, m.end()) for m in re.finditer(r"N{10,}", S, re.I)]
print(f"# query {a.query}: {chrom}, {L} bp, {len(bl)} blocks; runs of >=10 N: "
      + (", ".join(f"{x}-{y}" for x, y in nruns) if nruns else "none"))

rows = []
for b1, b2 in zip(bl, bl[1:]):
    q1e = max(int(b1["query_start"]), int(b1["query_end"]))
    q2s = min(int(b2["query_start"]), int(b2["query_end"]))
    r_jump = abs(int(b2["ref_start"]) - int(b1["ref_end"]))
    if r_jump < a.min_gap and b1["strand"] == b2["strand"]:
        continue
    left, right = min(q1e, q2s), max(q1e, q2s)
    if right - left > 20000:      # a long gap between blocks (island, deletion): test both ends
        tests = [(left, left + 1), (right - 1, right)]
    else:
        tests = [(left, right)]
    for x, y in tests:
        rows.append(dict(junction=f"{x}-{y}", ref_jump_bp=r_jump, strand_change=b1["strand"] != b2["strand"],
                         n_overlap=any(s <= y and e >= x for s, e in nruns),
                         spanning_pairs=spanning_pairs(a.bam, chrom, x, y, a.max_insert),
                         min_depth=depth_min(a.bam, chrom, x, y)))

rng = random.Random(a.seed); cs, cd = [], []
for _ in range(a.controls):
    x = rng.randint(a.max_insert + 1, L - a.max_insert - 2)
    cs.append(spanning_pairs(a.bam, chrom, x, x + 1, a.max_insert)); cd.append(depth_min(a.bam, chrom, x, x + 1))
q = lambda v, p: sorted(v)[max(0, int(p * len(v)) - 1)]
print(f"# controls ({a.controls} random positions): spanning pairs median {statistics.median(cs)}, 1st percentile {q(cs, 0.01)}; "
      f"depth median {statistics.median(cd)}, 1st percentile {q(cd, 0.01)}")
print("junction_query\tref_jump_bp\tstrand_change\ton_N_run\tspanning_pairs\tmin_depth\tverdict")
low = q(cs, 0.01)
for r in rows:
    if r["n_overlap"] or r["spanning_pairs"] == 0:
        v = "likely assembly join"
    elif r["spanning_pairs"] < low:
        v = "weakly supported"
    else:
        v = "supported by read pairs"
    print(f"{r['junction']}\t{r['ref_jump_bp']}\t{r['strand_change']}\t{r['n_overlap']}\t{r['spanning_pairs']}\t{r['min_depth']}\t{v}")
