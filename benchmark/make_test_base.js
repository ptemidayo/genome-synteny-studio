#!/usr/bin/env node
// make_test_base.js OUTDIR [genes]
// Writes a synthetic annotated chromosome (base.fna + base.gff3) for a quick test of the benchmark
// pipeline when no real genome is at hand. Use a real annotated genome for the paper.
const fs = require("fs"), path = require("path");
require(path.join(__dirname, "..", "src", "engine.js"));
const E = globalThis.SyntenyEngine;
const out = process.argv[2] || "test_base", n = +(process.argv[3] || 3500);
fs.mkdirSync(out, { recursive: true });
const A = E.makeExample(n)[1];
fs.writeFileSync(path.join(out, "base.fna"), ">base\n" + A.seq.match(/.{1,80}/g).join("\n") + "\n");
let g = "##gff-version 3\n";
for (const x of A.genes) g += ["base", "sim", "CDS", x.s, x.e, ".", x.strand > 0 ? "+" : "-", "0", `ID=${x.locus};locus_tag=${x.locus}${x.name ? ";gene=" + x.name : ""};product=${x.product}`].join("\t") + "\n";
fs.writeFileSync(path.join(out, "base.gff3"), g);
console.log(`${out}: ${A.seq.length} bp, ${A.genes.length} CDS`);
