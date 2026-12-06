#!/usr/bin/env python3
"""
dnaA_table.py - position and strand of dnaA in each deposited genome, for reporting how each
chromosome was deposited and how Genome Synteny Studio re-oriented it.

  python3 dnaA_table.py --genome HD100 hd100.fna hd100.gff3 --genome Bd5 bd5.fna bd5.gff3 ... \
                        [--summary case_hd100/summary.json] > dnaA_table.tsv

dnaA is found in the GFF3 by gene name (gene=dnaA / Name=dnaA) or by product
("chromosomal replication initiator protein DnaA"). A chromosome in the conventional orientation
has dnaA on the + strand near position 1. --summary adds the orientation log of a gss_cli run
(rotation and reverse complementation relative to the reference of that run).
"""
import argparse, json, re, sys


def fasta_lengths(path):
    lens, cur = {}, None
    op = __import__("gzip").open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].split()[0]; lens[cur] = 0
            elif cur:
                lens[cur] += len(line.strip())
    return lens


def find_dnaA(gff):
    op = __import__("gzip").open if gff.endswith(".gz") else open
    hits = []
    with op(gff, "rt") as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            at = f[8]
            if re.search(r"(^|;)(gene|Name)=dnaA(;|$)", at) or re.search(r"product=chromosomal replication initiat(or|ion) protein DnaA", at, re.I):
                tag = re.search(r"locus_tag=([^;]+)", at)
                hits.append((f[0], int(f[3]), int(f[4]), f[6], tag.group(1) if tag else ""))
    return hits


ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--genome", nargs=3, action="append", metavar=("LABEL", "FASTA", "GFF3"), required=True)
ap.add_argument("--summary", help="summary.json of a gss_cli run, for its orientation log")
a = ap.parse_args()
print("genome\tsequences\tlength_bp\tdnaA_locus_tag\tdnaA_seqid\tdnaA_start\tdnaA_end\tdnaA_strand\t"
      "distance_from_position_1_bp\tconventional_orientation")
for label, fa, gff in a.genome:
    lens = fasta_lengths(fa)
    hits = find_dnaA(gff)
    if not hits:
        print(f"{label}\t{len(lens)}\t{sum(lens.values())}\tnot found\t\t\t\t\t\t")
        continue
    for seqid, s, e, strand, tag in hits:
        L = lens.get(seqid, sum(lens.values()))
        start = s if strand == "+" else e           # first base of the gene in its own direction
        dist = min(start - 1, L - start)            # circular distance to position 1
        conv = "yes" if strand == "+" and dist <= 0.01 * L else ("rotated" if strand == "+" else "reverse strand")
        print(f"{label}\t{len(lens)}\t{L}\t{tag}\t{seqid}\t{s}\t{e}\t{strand}\t{dist}\t{conv}")
if a.summary:
    js = json.load(open(a.summary))
    log = js.get("orientation") or js.get("rotLog") or js.get("orientation_log") or []
    print("\n# orientation log of " + a.summary, file=sys.stdout)
    for line in (log if isinstance(log, list) else [log]):
        print("# " + str(line))
