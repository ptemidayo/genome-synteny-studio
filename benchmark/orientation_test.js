#!/usr/bin/env node
/*
 orientation_test.js - does Genome Synteny Studio restore the start and strand of chromosomes
 that were rotated and reverse-complemented? Also compares the GC-skew origin estimate with
 the annotated dnaA.

   node orientation_test.js --out orientation.tsv --trials 20 [--seed 1] \
        --genome genomeA.fna genomeA.gff3 [--name A] --genome genomeB.fna genomeB.gff3 ...

 For every genome (largest sequence only) and trial, a copy is rotated by a random offset and,
 with probability 0.5, reverse-complemented. The copy is compared with the original twice:
 with annotation (GFF3) and as FASTA only (genes predicted). A trial succeeds when, after the
 run, the copy reads in the reference's direction (<10% of the reference in inverted blocks)
 and the partner of the reference's first gene lies within 5 genes of the copy's start.
 Output: one row per genome x trial x mode, then a summary on stderr.
 A second table (<out>.origin.tsv) gives, per genome, the distance between the GC-skew
 origin estimate and the annotated dnaA (when a gene named dnaA exists).
*/
const fs = require("fs"), path = require("path");
require(path.join(__dirname, "..", "src", "engine.js"));
const E = globalThis.SyntenyEngine;

const args = process.argv.slice(2), genomes = [];
let out = "orientation.tsv", trials = 20, seed = 1;
for (let i = 0; i < args.length; i++) {
  if (args[i] === "--genome") genomes.push([args[++i], args[++i], null]);
  else if (args[i] === "--name") { if (!genomes.length) { console.error("--name must follow --genome"); process.exit(2); } genomes[genomes.length - 1][2] = args[++i]; }
  else if (args[i] === "--out") out = args[++i];
  else if (args[i] === "--trials") trials = +args[++i];
  else if (args[i] === "--seed") seed = +args[++i];
  else { console.error("unknown argument " + args[i]); process.exit(2); }
}
if (!genomes.length) { console.error("give at least one --genome FASTA GFF3"); process.exit(2); }
let st = seed >>> 0;
const rnd = () => { st = (st + 0x6D2B79F5) | 0; let t = Math.imul(st ^ (st >>> 15), 1 | st); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
const comp = { A: "T", C: "G", G: "C", T: "A" };
const rc = s => { let o = ""; for (let i = s.length - 1; i >= 0; i--) o += comp[s[i]] || "N"; return o; };
const OPTS = { k: 4, minId: 30, minCov: 50, minShared: 3, maxOcc: 80, maxSkip: 8, maxGapKb: 20, minGenes: 3, rotate: true, minOrf: 300 };

function run(refFiles, qFiles) {
  let R = null;
  E.handle({ cmd: "run", genomes: [{ label: "ref", files: refFiles }, { label: "query", files: qFiles }], order: [0, 1], ref: 0, opts: OPTS },
    m => { if (m.type === "done") R = m.result; if (m.type === "error") throw new Error(m.msg); });
  return R;
}

const rows = [["genome", "trial", "mode", "rotation_bp", "reverse_complemented", "inverted_fraction", "start_offset_genes", "success", "orientation_note"].join("\t")];
const orows = [["genome", "length_bp", "dnaA_start", "gc_skew_origin", "distance_bp", "distance_fraction"].join("\t")];
const tally = {};
for (const [fa, gff, label] of genomes) {
  const name = label || path.basename(fa).replace(/\.[^.]+$/, "");
  const recs = E.parseFasta(fs.readFileSync(fa, "utf8"));
  const best = recs.reduce((a, b) => (b.seq.length > a.seq.length ? b : a));
  const seq = best.seq.toUpperCase(), L = seq.length;
  const gl = fs.readFileSync(gff, "utf8").split("\n").filter(l => l && !l.startsWith("#") && l.split("\t")[0] === best.id && l.split("\t")[2] === "CDS");
  const gffText = "##gff-version 3\n" + gl.map(l => l.split("\t").map((x, i) => (i === 0 ? "chr" : x)).join("\t")).join("\n") + "\n";
  const refFa = { name: "ref.fna", text: ">chr\n" + seq + "\n" }, refGff = { name: "ref.gff3", text: gffText };
  const G0 = E.buildGenome({ key: "G1", label: name, files: [refFa, refGff] }, OPTS);
  const di = G0.genes.findIndex(g => /^dnaA$/i.test(g.name || ""));
  if (di >= 0) {
    const d = Math.abs(G0.genes[di].s - G0.ori), dist = Math.min(d, L - d);
    orows.push([name, L, G0.genes[di].s, G0.ori, dist, (dist / L).toFixed(4)].join("\t"));
  }
  for (let t = 1; t <= trials; t++) {
    const rot = Math.floor(rnd() * L), flip = rnd() < 0.5;
    let q = seq.slice(rot) + seq.slice(0, rot);
    if (flip) q = rc(q);
    const qg = gl.map(l => {
      const f = l.split("\t"); let s = +f[3], e = +f[4], strand = f[6];
      s = ((s - 1 - rot + L) % L) + 1; e = ((e - 1 - rot + L) % L) + 1;
      if (e < s) return null;                                   // gene spans the new origin: drop it
      if (flip) { [s, e] = [L - e + 1, L - s + 1]; strand = strand === "+" ? "-" : "+"; }
      f[0] = "chr"; f[3] = s; f[4] = e; f[6] = strand; return f.join("\t");
    }).filter(Boolean);
    const qFa = { name: "query.fna", text: ">chr\n" + q + "\n" }, qGff = { name: "query.gff3", text: "##gff-version 3\n" + qg.join("\n") + "\n" };
    for (const mode of ["annotated", "fasta_only"]) {
      const R = run(mode === "annotated" ? [refFa, refGff] : [refFa], mode === "annotated" ? [qFa, qGff] : [qFa]);
      const X = R.order.find(k => k !== R.ref), s = R.vs[X].stats, refLen = R.genomes[R.ref].len;
      const invFrac = s.invBp / refLen;
      const j = R.vs[X].pRef[0], n = R.genomes[X].genes.length;
      const off = j >= 0 ? Math.min(j, n - j) : -1;
      const ok = invFrac < 0.1 && off >= 0 && off <= 5;
      rows.push([name, t, mode, rot, flip ? "yes" : "no", invFrac.toFixed(4), off, ok ? "yes" : "no", (R.rotLog || []).join(" | ")].join("\t"));
      const key = `${name}\t${mode}`; tally[key] = tally[key] || [0, 0]; tally[key][0] += ok; tally[key][1]++;
      process.stderr.write(`  ${name} trial ${t} ${mode}: ${ok ? "ok" : "FAILED"} (inverted ${(100 * invFrac).toFixed(1)}%, start offset ${off} genes)\n`);
    }
  }
}
fs.writeFileSync(out, rows.join("\n") + "\n");
fs.writeFileSync(out.replace(/\.tsv$/, "") + ".origin.tsv", orows.join("\n") + "\n");
console.error("\nSuccess rate (genome, mode, restored/trials):");
for (const [k, [ok, n]] of Object.entries(tally)) console.error(`  ${k.replace("\t", "  ")}  ${ok}/${n}`);
