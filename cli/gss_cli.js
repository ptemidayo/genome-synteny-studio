#!/usr/bin/env node
/*
 gss_cli.js - command-line runner for the Genome Synteny Studio engine (same code as the web page).

 Usage:
   node gss_cli.js --out DIR [--ref 1] [--no-rotate] [--min-id 30] [--min-cov 50] [--k 4]
                   [--max-skip 8] [--max-gap-kb 20] [--min-genes 3] [--min-orf 300]
                   --genome "Label A" fileA.gbk
                   --genome "Label B" fileB.fna fileB.gff3  ...   (2-5 genomes; files may be .gz)

 --ref is the 1-based position of the reference among the --genome arguments (default 1).
 Writes to DIR:
   blocks.tsv     collinear blocks, reference vs every other genome (1-based coordinates)
   partners.tsv   reference genes with their reciprocal best hit in every other genome
   anchors.tsv    the same gene pairs with coordinates in both genomes
   summary.json   per-genome and per-comparison statistics, orientation log, run time
   result.json    the full result (loadable by the web page's "Save results" format)
*/
const fs = require("fs"), path = require("path"), zlib = require("zlib");
require(path.join(__dirname, "..", "src", "engine.js"));
const E = globalThis.SyntenyEngine;

function parseArgs(argv) {
  const a = { genomes: [], ref: 1, out: null, opts: {} };
  const num = { "--min-id": "minId", "--min-cov": "minCov", "--k": "k", "--max-skip": "maxSkip", "--max-gap-kb": "maxGapKb", "--min-genes": "minGenes", "--min-orf": "minOrf" };
  for (let i = 0; i < argv.length; i++) {
    const x = argv[i];
    if (x === "--genome") {
      const label = argv[++i], files = [];
      while (i + 1 < argv.length && !argv[i + 1].startsWith("--")) files.push(argv[++i]);
      if (!files.length) die(`--genome "${label}" has no files`);
      a.genomes.push({ label, files });
    } else if (x === "--out") a.out = argv[++i];
    else if (x === "--ref") a.ref = +argv[++i];
    else if (x === "--no-rotate") a.opts.rotate = false;
    else if (num[x]) a.opts[num[x]] = +argv[++i];
    else if (x === "-h" || x === "--help") { console.log(fs.readFileSync(__filename, "utf8").split("*/")[0]); process.exit(0); }
    else die(`unknown argument ${x}`);
  }
  if (a.genomes.length < 2 || a.genomes.length > 5) die("give 2-5 --genome arguments");
  if (!a.out) die("--out is required");
  if (!(a.ref >= 1 && a.ref <= a.genomes.length)) die("--ref must be between 1 and the number of genomes");
  return a;
}
function die(m) { console.error("gss_cli: " + m); process.exit(2); }
function readText(f) { const b = fs.readFileSync(f); return (/\.gz$/i.test(f) ? zlib.gunzipSync(b) : b).toString("utf8"); }

const a = parseArgs(process.argv.slice(2));
const msg = {
  cmd: "run", ref: a.ref - 1, order: a.genomes.map((g, i) => i), opts: a.opts,
  genomes: a.genomes.map(g => ({ label: g.label, fallback: path.basename(g.files[0]).replace(/\.gz$/i, "").replace(/\.[^.]+$/, ""),
    files: g.files.map(f => ({ name: path.basename(f).replace(/\.gz$/i, ""), text: readText(f) })) }))
};
const t0 = Date.now();
let last = -1;
E.handle(msg, m => {
  if (m.type === "progress") { const p = Math.floor(m.pct / 10); if (p !== last) { last = p; process.stderr.write(`  ${Math.round(m.pct)}% ${m.msg}\n`); } return; }
  if (m.type === "error") die(m.msg);
  if (m.type !== "done") return;
  const R = m.result, G = R.genomes, ref = R.ref, others = R.order.filter(k => k !== ref);
  fs.mkdirSync(a.out, { recursive: true });
  const L = [["comparison", "ref_genome", "ref_start", "ref_end", "query_genome", "query_start", "query_end", "strand", "gene_pairs", "mean_aa_identity"].join("\t")];
  for (const X of others) for (const b of R.vs[X].blocks)
    L.push([`${G[ref].label} vs ${G[X].label}`, G[ref].label, b[0], b[1], G[X].label, b[2], b[3], b[4] === 1 ? "+" : "-", b[5], b[6]].join("\t"));
  fs.writeFileSync(path.join(a.out, "blocks.tsv"), L.join("\n") + "\n");
  const P = [["ref_locus_tag", "ref_gene", "ref_product", "ref_start", "ref_end", "ref_strand", ...others.flatMap(X => [`${G[X].label}:locus_tag`, `${G[X].label}:aa_identity`, `${G[X].label}:syntenic`])].join("\t")];
  G[ref].genes.forEach((g, i) => {
    if (g[3] !== "C") return;
    const row = [g[4], g[5], g[6], g[0], g[1], g[2] === 1 ? "+" : "-"];
    for (const X of others) { const j = R.vs[X].pRef[i]; row.push(j >= 0 ? G[X].genes[j][4] : "", j >= 0 ? R.vs[X].iRef[i] : "", j >= 0 ? (R.vs[X].sRef[i] ? "yes" : "no") : ""); }
    P.push(row.join("\t"));
  });
  fs.writeFileSync(path.join(a.out, "partners.tsv"), P.join("\n") + "\n");
  const A = [["query_genome", "ref_locus_tag", "ref_start", "ref_end", "query_locus_tag", "query_start", "query_end", "relative_strand", "aa_identity", "syntenic"].join("\t")];
  for (const X of others) G[ref].genes.forEach((g, i) => {
    const j = R.vs[X].pRef[i]; if (j < 0) return; const h = G[X].genes[j];
    A.push([G[X].label, g[4], g[0], g[1], h[4], h[0], h[1], g[2] * h[2] === 1 ? "+" : "-", R.vs[X].iRef[i], R.vs[X].sRef[i] ? "yes" : "no"].join("\t"));
  });
  fs.writeFileSync(path.join(a.out, "anchors.tsv"), A.join("\n") + "\n");
  const seconds = (Date.now() - t0) / 1000;
  const summary = { seconds, reference: G[ref].label, rotLog: R.rotLog, opts: R.opts,
    genomes: R.order.map(k => ({ label: G[k].label, length: G[k].len, gc: G[k].gc, contigs: G[k].contigs.length, cds: G[k].genes.filter(x => x[3] === "C").length, genesFrom: G[k].genesFrom })),
    comparisons: others.map(X => ({ query: G[X].label, ...R.vs[X].stats })) };
  fs.writeFileSync(path.join(a.out, "summary.json"), JSON.stringify(summary, null, 1));
  fs.writeFileSync(path.join(a.out, "result.json"), JSON.stringify(R));
  process.stderr.write(`  done in ${seconds.toFixed(1)} s -> ${a.out}\n`);
});
