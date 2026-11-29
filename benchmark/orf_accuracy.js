#!/usr/bin/env node
/*
 orf_accuracy.js - how well does the built-in gene prediction (used for FASTA-only input) match
 a reference annotation (e.g. NCBI PGAP, Bakta or Prodigal)?

   node orf_accuracy.js --out orf_accuracy.tsv [--min-orf 300] \
        --genome genomeA.fna genomeA.gff3 [--name A] --genome genomeB.fna genomeB.gff3 ...

 A predicted gene matches an annotated CDS when strand and stop codon agree (the usual
 criterion, since start codons are ambiguous). Only annotated CDS at least --min-orf long are
 counted for sensitivity. Output columns: genome, length, G+C, annotated CDS (>= min), predicted,
 matched, sensitivity, precision, exact start agreement among matches.
*/
const fs = require("fs"), path = require("path");
require(path.join(__dirname, "..", "src", "engine.js"));
const E = globalThis.SyntenyEngine;
const args = process.argv.slice(2), genomes = [];
let out = "orf_accuracy.tsv", minOrf = 300;
for (let i = 0; i < args.length; i++) {
  if (args[i] === "--genome") genomes.push([args[++i], args[++i], null]);
  else if (args[i] === "--name") { if (!genomes.length) { console.error("--name must follow --genome"); process.exit(2); } genomes[genomes.length - 1][2] = args[++i]; }
  else if (args[i] === "--out") out = args[++i];
  else if (args[i] === "--min-orf") minOrf = +args[++i];
  else { console.error("unknown argument " + args[i]); process.exit(2); }
}
const rows = [["genome", "length_bp", "gc_percent", "annotated_cds", "predicted", "matched", "sensitivity", "precision", "start_agreement"].join("\t")];
for (const [fa, gff, label] of genomes) {
  const name = label || path.basename(fa).replace(/\.[^.]+$/, "");
  const recs = E.parseFasta(fs.readFileSync(fa, "utf8"));
  const lines = fs.readFileSync(gff, "utf8").split("\n");
  let ann = 0, pred = 0, match = 0, starts = 0, len = 0, gc = 0;
  for (const r of recs) {
    const seq = r.seq.toUpperCase(); len += seq.length;
    for (const c of seq) if (c === "G" || c === "C") gc++;
    const A = lines.map(l => l.split("\t")).filter(f => f.length > 8 && f[0] === r.id && f[2] === "CDS" && +f[4] - +f[3] + 1 >= minOrf)
      .map(f => ({ s: +f[3], e: +f[4], strand: f[6] === "+" ? 1 : -1 }));
    const key = g => (g.strand === 1 ? "+" + g.e : "-" + g.s);
    const amap = new Map(A.map(g => [key(g), g]));
    const P = E.predictOrfs(seq, minOrf).map(o => ({ s: o[0], e: o[1], strand: o[2] }));
    ann += A.length; pred += P.length;
    for (const p of P) { const g = amap.get(key(p)); if (g) { match++; if (g.s === p.s && g.e === p.e) starts++; } }
  }
  rows.push([name, len, (100 * gc / len).toFixed(2), ann, pred, match, (match / ann).toFixed(4), (match / pred).toFixed(4), match ? (starts / match).toFixed(4) : ""].join("\t"));
  console.error(`  ${name}: sensitivity ${(100 * match / ann).toFixed(1)}%, precision ${(100 * match / pred).toFixed(1)}% (${match}/${ann} annotated, ${pred} predicted)`);
}
fs.writeFileSync(out, rows.join("\n") + "\n");
