/* Synteny engine — runs inside a Web Worker (also loadable in Node for testing).
   Input message: {cmd:"run", genomes:[{label, files:[{name,text}]}], order:[idx...], ref:idx, opts}
               or {cmd:"example", opts}
   Output: progress messages {type:"progress", pct, msg} and {type:"done", result} / {type:"error", msg}  */
(function (root) {
"use strict";

// ------------------------------------------------------------------ genetic code
const AA = "ARNDCQEGHILKMFPSTWYV";
const AAIDX = new Int8Array(128).fill(20);
for (let i = 0; i < 20; i++) { AAIDX[AA.charCodeAt(i)] = i; AAIDX[AA.toLowerCase().charCodeAt(i)] = i; }
const B62 = [
[4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0],
[-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3],
[-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3],
[-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3],
[0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
[-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2],
[-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2],
[0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3],
[-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3],
[-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3],
[-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1],
[-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2],
[-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1],
[-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1],
[-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2],
[1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2],
[0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0],
[-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3],
[-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1],
[0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4]];
const SUB = new Int8Array(21 * 21).fill(-1);
for (let i = 0; i < 20; i++) for (let j = 0; j < 20; j++) SUB[i * 21 + j] = B62[i][j];

const NT = new Int8Array(128).fill(-1);
NT[65] = 0; NT[67] = 1; NT[71] = 2; NT[84] = 3; NT[97] = 0; NT[99] = 1; NT[103] = 2; NT[116] = 3; NT[85] = 3; NT[117] = 3;
// codon index = 16*b1 + 4*b2 + b3 with A=0 C=1 G=2 T=3
const CODE = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
const START = new Set([14, 46, 62]); // ATG GTG TTG
function codonAt(s, i) {
  const a = NT[s.charCodeAt(i)], b = NT[s.charCodeAt(i + 1)], c = NT[s.charCodeAt(i + 2)];
  return (a < 0 || b < 0 || c < 0) ? -1 : a * 16 + b * 4 + c;
}
function revcomp(s) {
  const m = { A: "T", C: "G", G: "C", T: "A", a: "t", c: "g", g: "c", t: "a" };
  let o = new Array(s.length);
  for (let i = 0, n = s.length; i < n; i++) o[n - 1 - i] = m[s[i]] || "N";
  return o.join("");
}
function translate(nt) {
  let p = "";
  for (let i = 0; i + 2 < nt.length; i += 3) { const c = codonAt(nt, i); p += c < 0 ? "X" : CODE[c]; }
  if (p.length) p = "M" + p.slice(1);          // alternative start codons read as Met
  return p.replace(/\*$/, "");
}
function encodeProt(p) {
  const a = new Uint8Array(p.length);
  for (let i = 0; i < p.length; i++) { const c = p.charCodeAt(i); a[i] = c < 128 ? AAIDX[c] : 20; }
  return a;
}

// ------------------------------------------------------------------ parsers
function parseFasta(text) {
  const recs = []; let cur = null, buf = [];
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith(">")) { if (cur) { cur.seq = buf.join("").toUpperCase(); recs.push(cur); } cur = { id: line.slice(1).trim().split(/\s+/)[0], desc: line.slice(1).trim() }; buf = []; }
    else if (cur) buf.push(line.replace(/[^A-Za-z]/g, ""));
  }
  if (cur) { cur.seq = buf.join("").toUpperCase(); recs.push(cur); }
  return recs;
}
function parseGff(text) {
  const feats = []; let fasta = null;
  const lines = text.split(/\r?\n/);
  for (let k = 0; k < lines.length; k++) {
    const line = lines[k];
    if (line.startsWith("##FASTA")) { fasta = parseFasta(lines.slice(k + 1).join("\n")); break; }
    if (!line || line[0] === "#") continue;
    const f = line.split("\t"); if (f.length < 9) continue;
    const type = f[2];
    if (!/^(CDS|rRNA|tRNA|tmRNA|ncRNA)$/.test(type)) continue;
    const att = {};
    for (const kv of f[8].split(";")) { const i = kv.indexOf("="); if (i > 0) { try { att[kv.slice(0, i)] = decodeURIComponent(kv.slice(i + 1)); } catch (e) { att[kv.slice(0, i)] = kv.slice(i + 1); } } }
    feats.push({ seqid: f[0], type, s: +f[3], e: +f[4], strand: f[6] === "-" ? -1 : 1, id: att.ID || "", locus: att.locus_tag || att.ID || "", name: att.gene || "",
                 product: att.product || att.Name || "", pseudo: att.pseudo === "true" });
  }
  // merge multi-line features sharing an ID (e.g. frameshifted CDS)
  const byId = new Map(), out = [];
  for (const f of feats) {
    const key = f.id ? f.seqid + "|" + f.id : null;
    if (key && byId.has(key)) { const g = byId.get(key); g.s = Math.min(g.s, f.s); g.e = Math.max(g.e, f.e); continue; }
    if (key) byId.set(key, f); out.push(f);
  }
  return { feats: out, fasta };
}
function parseGenbank(text) {
  const recs = [];
  for (const chunk of text.split(/^\/\/\s*$/m)) {
    if (!/^LOCUS/m.test(chunk)) continue;
    const id = (chunk.match(/^LOCUS\s+(\S+)/m) || [, "contig"])[1];
    const org = (chunk.match(/^\s+ORGANISM\s+(.+)$/m) || [, ""])[1].trim();
    const strain = (chunk.match(/\/strain="([^"]+)"/) || [, ""])[1];
    const oi = chunk.search(/^ORIGIN/m);
    const seq = oi >= 0 ? chunk.slice(oi).split(/\r?\n/).slice(1).join("").replace(/[^A-Za-z]/g, "").toUpperCase() : "";
    const fi = chunk.search(/^FEATURES/m);
    const featText = fi >= 0 ? chunk.slice(fi, oi >= 0 ? oi : undefined) : "";
    const feats = [];
    const lines = featText.split(/\r?\n/).slice(1);
    let cur = null, lastQ = null;
    const flush = () => { if (cur) feats.push(cur); cur = null; };
    for (const line of lines) {
      const m = line.match(/^ {5}(\S+)\s+(.+)$/);
      if (m) {
        flush(); cur = { type: m[1], loc: m[2].trim(), q: {} }; lastQ = null; continue;
      }
      if (!cur) continue;
      const t = line.trim();
      const q = t.match(/^\/(\w+)(?:=(.*))?$/);
      if (q) { lastQ = q[1]; cur.q[lastQ] = (q[2] || "").replace(/^"/, ""); }
      else if (lastQ) cur.q[lastQ] += (lastQ === "translation" ? "" : " ") + t;
      else cur.loc += t;
    }
    flush();
    const out = [];
    for (const f of feats) {
      if (!/^(CDS|rRNA|tRNA|tmRNA|ncRNA)$/.test(f.type)) continue;
      const nums = (f.loc.match(/\d+/g) || []).map(Number); if (!nums.length) continue;
      const clean = s => (s || "").replace(/"$/, "").trim();
      out.push({ seqid: id, type: f.type, s: Math.min(...nums), e: Math.max(...nums), strand: /complement/.test(f.loc) ? -1 : 1,
                 locus: clean(f.q.locus_tag) || clean(f.q.protein_id) || "", name: clean(f.q.gene), product: clean(f.q.product),
                 translation: clean(f.q.translation).replace(/\s+/g, ""), pseudo: "pseudo" in f.q || "pseudogene" in f.q });
    }
    recs.push({ id, seq, feats: out, org, strain });
  }
  return recs;
}

// ------------------------------------------------------------------ gene prediction (when no annotation is given)
// Self-trained, in the spirit of GeneMark/Prodigal:
//  1. candidates = longest open reading frames (ATG/GTG/TTG ... stop) of at least minLen bp, both strands;
//  2. initial genes = longest non-overlapping candidates (in G+C-rich genomes ranked by the G+C excess at
//     the third codon position, which separates real genes from long spurious frames);
//  3. a codon-pair model is trained on genes >= 600 bp: coding = the genes in frame, non-coding = the same
//     DNA in the two other frames and on the opposite strand; every candidate gets a log-likelihood score;
//  4. candidates with a positive score are kept best first, at most 60 bp overlap; a candidate that overlaps
//     a kept gene may move to a later in-frame start codon; steps 3-4 are repeated three times.
const GF_N = { A: 0, C: 1, G: 2, T: 3 };
function gfCodon(s, i) { const a = GF_N[s[i]], b = GF_N[s[i + 1]], c = GF_N[s[i + 2]]; return a === undefined || b === undefined || c === undefined ? -1 : a * 16 + b * 4 + c; }
const GF_STOP = new Set([48, 50, 56]), GF_START = new Set([14, 46, 62]);   // TAA TAG TGA / ATG GTG TTG
function gfCandidates(seq, minLen) {
  const L = seq.length, out = [];
  for (const strand of [1, -1]) {
    const s = strand === 1 ? seq : revcomp(seq);
    for (let f = 0; f < 3; f++) {
      let start = -1;
      for (let i = f; i + 2 < L; i += 3) {
        const c = gfCodon(s, i);
        if (c < 0) { start = -1; continue; }
        if (GF_STOP.has(c)) {
          if (start >= 0 && i + 3 - start >= minLen) {
            const a = start, b = i + 2;
            out.push({ s: strand === 1 ? a + 1 : L - b, e: strand === 1 ? b + 1 : L - a, strand, nt: s.slice(a, b + 1) });
          }
          start = -1;
        } else if (start < 0 && GF_START.has(c)) start = i;
      }
    }
  }
  return out;
}
function gfPairs(cnt, nt, off, w) {
  let prev = -1;
  for (let i = off; i + 2 < nt.length; i += 3) { const c = gfCodon(nt, i); if (c < 0) { prev = -1; continue; } if (prev >= 0) cnt[prev * 64 + c] += w; prev = c; }
}
function gfTrain(genes) {
  const C = new Float64Array(4096).fill(0.5), N = new Float64Array(4096).fill(0.5);
  for (const g of genes) {
    gfPairs(C, g.nt, 0, 1); gfPairs(N, g.nt, 1, 0.5); gfPairs(N, g.nt, 2, 0.5);
    const r = revcomp(g.nt); for (let k = 0; k < 3; k++) gfPairs(N, r, k, 1 / 3);
  }
  const LR = new Float64Array(4096);
  for (let a = 0; a < 64; a++) {
    let sc = 0, sn = 0; for (let b = 0; b < 64; b++) { sc += C[a * 64 + b]; sn += N[a * 64 + b]; }
    for (let b = 0; b < 64; b++) LR[a * 64 + b] = Math.log((C[a * 64 + b] / sc) / (N[a * 64 + b] / sn));
  }
  return LR;
}
function gfScore(nt, LR) {
  let s = 0, prev = -1;
  for (let i = 0; i + 2 < nt.length - 3; i += 3) { const c = gfCodon(nt, i); if (c < 0) { prev = -1; continue; } if (prev >= 0) s += LR[prev * 64 + c]; prev = c; }
  return s;
}
function gfSelect(cands, key, L, maxOv, minLen) {
  const sorted = cands.slice().sort((a, b) => b[key] - a[key]);
  const used = new Uint8Array(L + 2), out = [];
  const ovl = (s, e) => { let o = 0; for (let p = s; p <= e; p++) o += used[p]; return o; };
  for (const g of sorted) {
    if (!(g[key] > 0)) break;
    let s = g.s, e = g.e;
    if (ovl(s, e) > maxOv) {
      let ok = false;
      for (let k = 3; g.nt.length - k >= minLen; k += 3) {
        const c = gfCodon(g.nt, k); if (!GF_START.has(c)) continue;
        const ns = g.strand === 1 ? g.s + k : g.s, ne = g.strand === 1 ? g.e : g.e - k;
        if (ovl(ns, ne) <= maxOv) { s = ns; e = ne; ok = true; break; }
      }
      if (!ok) continue;
    }
    for (let p = s; p <= e; p++) used[p] = 1;
    out.push({ s, e, strand: g.strand, len: g.len, nt: g.nt });
  }
  return out;
}
function predictOrfs(seq, minLen) {
  minLen = minLen || 300;
  const L = seq.length, cands = gfCandidates(seq, minLen);
  if (!cands.length) return [];
  let gc = 0, acgt = 0;
  for (let i = 0; i < L; i++) { const c = seq.charCodeAt(i); if (c === 71 || c === 67) { gc++; acgt++; } else if (c === 65 || c === 84) acgt++; }
  gc /= Math.max(1, acgt);
  for (const g of cands) {
    g.len = g.e - g.s + 1;
    const k = [0, 0, 0]; let n = 0;
    for (let i = 0; i + 2 < g.nt.length; i += 3) { n++; for (let j = 0; j < 3; j++) { const c = g.nt[i + j]; if (c === "G" || c === "C") k[j]++; } }
    g.s0 = g.len * (1 + 3 * (k[2] - Math.max(k[0], k[1])) / Math.max(1, n));
  }
  let sel = gfSelect(cands, gc > 0.55 ? "s0" : "len", L, 60, minLen);
  for (let it = 0; it < 3; it++) {
    const train = sel.filter(g => g.len >= 600);
    if (train.length < 50) break;                       // too little DNA to train on: keep the length-based genes
    const LR = gfTrain(train);
    for (const g of cands) g.sc = gfScore(g.nt, LR);
    sel = gfSelect(cands, "sc", L, 60, minLen);
  }
  return sel.map(g => [g.s, g.e, g.strand]).sort((x, y) => x[0] - y[0]);
}

// ------------------------------------------------------------------ build one genome from its files
function cleanDesc(d) {
  let t = d.replace(/^\S+\s*/, "").replace(/,?\s*(complete genome|complete sequence|whole genome shotgun sequence|genome assembly.*|chromosome.*|plasmid.*|contig.*|scaffold.*|\bDNA\b.*)$/i, "").trim();
  return /^[A-Z][a-z]+ /.test(t) && t.length < 90 ? t : "";
}
function buildGenome(spec, opts) {
  let contigs = [], feats = [], org = "", fromAnnot = false, fdesc = "", notes = [];
  for (const f of spec.files) {
    const t = f.text, n = f.name.toLowerCase();
    if (/^LOCUS/m.test(t.slice(0, 5000)) || /\.(gb|gbk|gbff|genbank)$/.test(n)) {
      for (const r of parseGenbank(t)) { contigs.push({ id: r.id, seq: r.seq }); feats.push(...r.feats); org = org || (r.org + (r.strain && r.org.indexOf(r.strain) < 0 ? " " + r.strain : "")); }
      fromAnnot = true;
    } else if (/^##gff-version|\t(CDS|gene)\t/m.test(t.slice(0, 20000)) || /\.gff3?$/.test(n)) {
      const g = parseGff(t); feats.push(...g.feats); fromAnnot = true;
      if (g.fasta) contigs.push(...g.fasta.map(r => ({ id: r.id, seq: r.seq })));
    } else if (/^>/m.test(t.slice(0, 1000))) {
      const recs = parseFasta(t); contigs.push(...recs.map(r => ({ id: r.id, seq: r.seq })));
      if (!fdesc && recs.length) fdesc = cleanDesc(recs[0].desc);
    }
  }
  if (!contigs.length) throw new Error(`${spec.label}: no sequence found. Add a FASTA or GenBank file (a GFF3 alone needs a ##FASTA section).`);
  // concatenate contigs (largest first) with 100-N spacers
  contigs.sort((a, b) => b.seq.length - a.seq.length);
  const off = new Map(); let pos = 0; const parts = [], ctg = [];
  for (const c of contigs) { off.set(c.id, pos); ctg.push([pos + 1, pos + c.seq.length, c.id]); parts.push(c.seq); pos += c.seq.length + 100; }
  const seq = parts.join("N".repeat(100)); const L = seq.length;
  let gcN = 0, atN = 0;
  for (let i = 0; i < L; i++) { const c = seq.charCodeAt(i); if (c === 71 || c === 67) gcN++; else if (c === 65 || c === 84) atN++; }
  const genes = [];
  const lenOf = new Map(contigs.map(c => [c.id, c.seq.length]));
  const usable = feats.filter(f => off.has(f.seqid) && (f.e - f.s < 100000 || f.type !== "CDS") && f.e <= lenOf.get(f.seqid));
  if (fromAnnot && feats.length && !usable.length) notes.push("annotation sequence names did not match the sequence file, so genes were predicted instead");
  else if (fromAnnot && !feats.length) notes.push("no gene features found in the annotation, so genes were predicted instead");
  if (fromAnnot && usable.length) {
    for (const f of usable) {
      const o = off.get(f.seqid), s = f.s + o, e = f.e + o;
      let prot = null, type = f.type === "CDS" ? (f.pseudo ? "P" : "C") : f.type === "rRNA" ? "R" : f.type === "tRNA" ? "T" : "N";
      if (type === "C") {
        prot = f.translation || translate(f.strand === 1 ? seq.slice(s - 1, e) : revcomp(seq.slice(s - 1, e)));
        if (prot.length < 30) type = "P";
      }
      genes.push({ s, e, strand: f.strand, type, locus: f.locus || `${spec.key}_${genes.length + 1}`, name: f.name || "", product: f.product || "", prot });
    }
  } else {
    const orfs = predictOrfs(seq, opts.minOrf || 300);
    orfs.forEach(([s, e, st], i) => genes.push({ s, e, strand: st, type: "C", locus: `${spec.key}_ORF${String(i + 1).padStart(5, "0")}`, name: "", product: "predicted ORF",
      prot: translate(st === 1 ? seq.slice(s - 1, e) : revcomp(seq.slice(s - 1, e))) }));
  }
  genes.sort((a, b) => a.s - b.s);
  // replication origin estimate for complete chromosomes: minimum of the cumulative GC skew (1 kb steps)
  let ori = 0;
  if (ctg.length === 1 && L > 200000) {
    let cum = 0, mn = Infinity, w = 0;
    for (let i = 0; i < L; i++) {
      const c = seq.charCodeAt(i); if (c === 71) cum++; else if (c === 67) cum--;
      if (++w === 1000 || i === L - 1) { w = 0; if (cum < mn) { mn = cum; ori = i + 1; } }
    }
  }
  return { label: spec.label || org || fdesc || spec.fallback || spec.key, org, notes, ori, key: spec.key, len: L, gc: 100 * gcN / Math.max(1, gcN + atN), contigs: ctg, genes,
           genesFrom: fromAnnot && usable.length ? "annotation" : "predicted ORFs" };
}

// ------------------------------------------------------------------ protein k-mer index and alignment
function buildIndex(G, k) {
  const prots = G.genes.map(g => g.type === "C" && g.prot ? encodeProt(g.prot) : null);
  const K = Math.pow(20, k), cnt = new Uint32Array(K + 1);
  const keyAt = (a, p) => { let v = 0; for (let t = 0; t < k; t++) { const x = a[p + t]; if (x > 19) return -1; v = v * 20 + x; } return v; };
  for (const a of prots) if (a) for (let p = 0; p + k <= a.length; p++) { const v = keyAt(a, p); if (v >= 0) cnt[v + 1]++; }
  for (let i = 1; i <= K; i++) cnt[i] += cnt[i - 1];
  const total = cnt[K], pid = new Int32Array(total), ppos = new Int32Array(total), fill = cnt.slice(0, K);
  prots.forEach((a, j) => { if (a) for (let p = 0; p + k <= a.length; p++) { const v = keyAt(a, p); if (v >= 0) { const w = fill[v]++; pid[w] = j; ppos[w] = p; } } });
  return { k, prots, start: cnt, pid, ppos, keyAt };
}

let TB = new Uint8Array(1 << 18), HB = new Int32Array(1 << 18), EB = new Int32Array(1 << 18), FB = new Int32Array(1 << 18);
function swBanded(q, s, diag, W) {      // local Smith-Waterman, affine gaps (11/1), band around diagonal q-s=diag
  const m = q.length, n = s.length, BW = 2 * W + 1, GO = 12, GE = 1, NEG = -1e9;
  const NC = (m + 1) * BW;
  if (TB.length < NC) { TB = new Uint8Array(NC * 2); HB = new Int32Array(NC * 2); EB = new Int32Array(NC * 2); FB = new Int32Array(NC * 2); }
  const H = HB, E = EB, F = FB;
  H.fill(0, 0, BW); E.fill(NEG, 0, BW); F.fill(NEG, 0, BW);
  let best = 0, bi = 0, bk = 0;
  for (let i = 1; i <= m; i++) {
    const row = i * BW, prow = (i - 1) * BW, j0 = i - diag - W, qi = q[i - 1] * 21;
    for (let kk = 0; kk < BW; kk++) {
      const j = j0 + kk; const c = row + kk;
      if (j < 1 || j > n) { H[c] = 0; E[c] = NEG; F[c] = NEG; TB[c] = 0; continue; }
      // E: from (i-1, j) -> band offset kk+1 in previous row
      let e = NEG, eb = 0;
      if (kk + 1 < BW) { const h1 = H[prow + kk + 1] - GO, e1 = E[prow + kk + 1] - GE; if (h1 >= e1) { e = h1; eb = 0; } else { e = e1; eb = 1; } }
      // F: from (i, j-1) -> offset kk-1 in this row
      let f = NEG, fb = 0;
      if (kk > 0) { const h2 = H[c - 1] - GO, f2 = F[c - 1] - GE; if (h2 >= f2) { f = h2; fb = 0; } else { f = f2; fb = 1; } }
      const d = H[prow + kk] + SUB[qi + s[j - 1]];
      let h = 0, hb = 0;
      if (d > h) { h = d; hb = 1; }
      if (e > h) { h = e; hb = 2; }
      if (f > h) { h = f; hb = 3; }
      H[c] = h; E[c] = e; F[c] = f;
      TB[c] = hb | (eb << 2) | (fb << 3);
      if (h > best) { best = h; bi = i; bk = kk; }
    }
  }
  if (best <= 0) return null;
  // traceback
  let i = bi, kk = bk, state = 0, match = 0, cols = 0, qEnd = bi, sEnd = bi - diag - W + bk, qStart = bi, sStart = sEnd;
  while (i > 0) {
    const c = i * BW + kk, t = TB[c], j = i - diag - W + kk;
    if (state === 0) {
      const hb = t & 3;
      if (hb === 0) break;
      if (hb === 1) { cols++; if (q[i - 1] === s[j - 1] && q[i - 1] < 20) match++; qStart = i; sStart = j; i--; continue; }   // kk unchanged on diagonal
      state = hb === 2 ? 1 : 2; continue;
    }
    if (state === 1) { const eb = (t >> 2) & 1; cols++; i--; kk++; if (!eb) state = 0; continue; }       // gap in subject
    if (state === 2) { const fb = (t >> 3) & 1; cols++; kk--; if (!fb) state = 0; continue; }            // gap in query
  }
  return { score: best, idy: cols ? match / cols : 0, covQ: (qEnd - qStart + 1) / m, covS: (sEnd - sStart + 1) / n };
}

function bestHits(A, B, idxB, opts, cache, swapKey, onTick) {
  const k = idxB.k, nB = B.genes.length, acc = new Int32Array(nB), dsum = new Float64Array(nB), touched = [];
  const res = new Int32Array(A.genes.length).fill(-1), resAln = new Array(A.genes.length).fill(null);
  const maxOcc = opts.maxOcc || 80;
  const protsA = A.genes.map(g => g.type === "C" && g.prot ? encodeProt(g.prot) : null);
  for (let i = 0; i < protsA.length; i++) {
    if (onTick && (i & 255) === 0) onTick(i / protsA.length);
    const q = protsA[i]; if (!q || q.length < 30) continue;
    for (let p = 0; p + k <= q.length; p++) {
      const v = idxB.keyAt(q, p); if (v < 0) continue;
      const a0 = idxB.start[v], a1 = idxB.start[v + 1];
      if (a1 - a0 > maxOcc) continue;
      for (let w = a0; w < a1; w++) { const j = idxB.pid[w]; if (acc[j] === 0) touched.push(j); acc[j]++; dsum[j] += p - idxB.ppos[w]; }
    }
    // top candidates
    let cand = touched.filter(j => acc[j] >= (opts.minShared || 3)).sort((x, y) => acc[y] - acc[x]).slice(0, 4);
    if (cand.length > 1) { const top = acc[cand[0]]; cand = cand.filter(j => acc[j] >= top * 0.2); }
    let best = -1, bestScore = 0, bestA = null;
    for (const j of cand) {
      const key = swapKey ? j * 1e6 + i : i * 1e6 + j;
      let aln = cache.get(key);
      if (aln === undefined) {
        const s = idxB.prots[j], diag = Math.round(dsum[j] / acc[j]);
        const W = Math.min(220, Math.max(40, Math.abs(q.length - s.length) + 24));
        aln = swBanded(q, s, diag, W);
        if (aln && swapKey) aln = { score: aln.score, idy: aln.idy, covQ: aln.covS, covS: aln.covQ };   // store in A->B orientation of the cache key
        cache.set(key, aln);
        if (aln && swapKey) aln = { score: aln.score, idy: aln.idy, covQ: aln.covS, covS: aln.covQ };
      } else if (aln && swapKey) aln = { score: aln.score, idy: aln.idy, covQ: aln.covS, covS: aln.covQ };
      if (!aln) continue;
      if (aln.idy * 100 < opts.minId || Math.min(aln.covQ, aln.covS) * 100 < opts.minCov) continue;
      if (aln.score > bestScore) { bestScore = aln.score; best = j; bestA = aln; }
    }
    res[i] = best; resAln[i] = bestA;
    for (const j of touched) { acc[j] = 0; dsum[j] = 0; }
    touched.length = 0;
  }
  return { best: res, aln: resAln };
}

function rbh(A, B, idx, opts, progress) {
  const cache = new Map();
  const ab = bestHits(A, B, idx[B.key], opts, cache, false, f => progress(f * 0.5));
  const ba = bestHits(B, A, idx[A.key], opts, cache, true, f => progress(0.5 + f * 0.5));
  const anchors = [];
  for (let i = 0; i < ab.best.length; i++) {
    const j = ab.best[i];
    if (j >= 0 && ba.best[j] === i) anchors.push({ a: i, b: j, idy: ab.aln[i].idy, cov: Math.min(ab.aln[i].covQ, ab.aln[i].covS) });
  }
  return anchors;
}

// ------------------------------------------------------------------ rotation to dnaA
function findDnaA(G) {
  return G.genes.findIndex(g => g.type === "C" && (/^dnaA$/i.test(g.name) || /chromosomal replication initiat|replication initiator protein dnaA|^DnaA\b/i.test(g.product)));
}
function rotateGenome(G, gi, flip) {
  const g0 = G.genes[gi], L = G.len;
  if (!flip) {
    const sh = g0.s - 1;
    for (const g of G.genes) { g.s = ((g.s - 1 - sh + L) % L) + 1; g.e = ((g.e - 1 - sh + L) % L) + 1; if (g.e < g.s) g.e = L; }
  } else {
    const end = g0.e;
    for (const g of G.genes) {
      const ns = ((end - g.e + L) % L) + 1, ne = ((end - g.s + L) % L) + 1;
      g.s = ns; g.e = ne < ns ? L : ne; g.strand = -g.strand;
    }
  }
  const order = G.genes.map((g, i) => i).sort((x, y) => G.genes[x].s - G.genes[y].s);
  const remap = new Int32Array(order.length); order.forEach((old, nw) => remap[old] = nw);
  G.genes = order.map(i => G.genes[i]);
  G.contigs = [[1, L, G.contigs[0][2]]];
  return remap;
}

// ------------------------------------------------------------------ chaining anchors into collinear blocks (gene order)
function chainBlocks(A, B, anchors, opts) {
  const maxSkip = opts.maxSkip, maxGap = opts.maxGapKb * 1000, minGenes = opts.minGenes;
  const sorted = anchors.map((x, i) => i).sort((p, q) => anchors[p].a - anchors[q].a);
  const blocks = [], active = [];
  for (const id of sorted) {
    const x = anchors[id]; let placed = false;
    for (let t = active.length - 1; t >= 0; t--) {
      const b = active[t], y = anchors[b.items[b.items.length - 1]];
      const dA = x.a - y.a, dB = x.b - y.b;
      if (dA > maxSkip) { active.splice(t, 1); continue; }
      if (dB === 0 || Math.abs(dB) > maxSkip) continue;
      const dir = Math.sign(dB); if (b.dir && dir !== b.dir) continue;
      const gapA = A.genes[x.a].s - A.genes[y.a].e, gapB = dir > 0 ? B.genes[x.b].s - B.genes[y.b].e : B.genes[y.b].s - B.genes[x.b].e;
      if (gapA > maxGap || gapB > maxGap) continue;
      b.dir = dir; b.items.push(id); placed = true;
      active.splice(t, 1); active.push(b); break;
    }
    if (!placed) { const b = { dir: 0, items: [id] }; blocks.push(b); active.push(b); if (active.length > 6) active.shift(); }
  }
  const out = [];
  for (const b of blocks) {
    if (b.items.length < minGenes) continue;
    let aS = Infinity, aE = 0, bS = Infinity, bE = 0, idy = 0;
    for (const id of b.items) {
      const x = anchors[id], ga = A.genes[x.a], gb = B.genes[x.b];
      aS = Math.min(aS, ga.s); aE = Math.max(aE, ga.e); bS = Math.min(bS, gb.s); bE = Math.max(bE, gb.e); idy += x.idy;
    }
    const bi = out.length;
    for (const id of b.items) anchors[id].block = bi;
    out.push({ aS, aE, bS, bE, dir: b.dir || 1, n: b.items.length, idy: idy / b.items.length });
  }
  for (const x of anchors) if (x.block === undefined) x.block = -1;
  return out;
}
function union(iv) {
  iv.sort((a, b) => a[0] - b[0]); let tot = 0, cs = null, ce = null;
  for (const [s, e] of iv) { if (ce === null || s > ce + 1) { if (ce !== null) tot += ce - cs + 1; cs = s; ce = e; } else ce = Math.max(ce, e); }
  return ce === null ? tot : tot + ce - cs + 1;
}

// ------------------------------------------------------------------ main pipeline
function analyse(genomes, orderKeys, refKey, opts, post) {
  const G = {}; for (const g of genomes) G[g.key] = g;
  const others = orderKeys.filter(k => k !== refKey);
  const pairs = new Map();      // "A|B" -> anchors (A,B keys)
  const want = [];
  for (let i = 0; i + 1 < orderKeys.length; i++) want.push([orderKeys[i], orderKeys[i + 1]]);
  for (const X of others) if (!want.some(([a, b]) => (a === refKey && b === X) || (a === X && b === refKey))) want.push([refKey, X]);
  post(12, "Indexing proteins");
  const idx = {}; for (const k of orderKeys) idx[k] = buildIndex(G[k], opts.k);
  want.forEach(([a, b], n) => {
    const base = 15 + 70 * n / want.length, span = 70 / want.length;
    post(base, `Comparing proteins: ${G[a].label} vs ${G[b].label}`);
    let last = 0;
    const anchors = rbh(G[a], G[b], idx, opts, f => { if (f - last > 0.1) { last = f; post(base + span * f, `Comparing proteins: ${G[a].label} vs ${G[b].label}`); } });
    pairs.set(a + "|" + b, anchors);
  });
  const getPair = (a, b) => {
    if (pairs.has(a + "|" + b)) return pairs.get(a + "|" + b).map(x => ({ ...x }));
    return pairs.get(b + "|" + a).map(x => ({ a: x.b, b: x.a, idy: x.idy, cov: x.cov }));
  };
  // rotation to dnaA
  const rotLog = [];
  if (opts.rotate) {
    // Complete (single-contig) chromosomes are rotated and oriented consistently. The orientation anchor is the reference,
    // or, when the reference is a draft, the complete genome nearest to it in track order. The anchor starts at dnaA
    // (by annotation) or at the GC-skew origin; every other complete genome starts at the partner of an already oriented
    // genome's first gene and is reverse-complemented when that partner lies on the opposite strand.
    const remapPairs = (k, remap) => { for (const [key, an] of pairs) { const [a, b] = key.split("|"); for (const x of an) { if (a === k) x.a = remap[x.a]; if (b === k) x.b = remap[x.b]; } } };
    const atOri = X => { if (!X.ori || !X.genes.length) return -1; const i = X.genes.findIndex(g => g.s >= X.ori); return i < 0 ? 0 : i; };
    const hasPair = (a, b) => pairs.has(a + "|" + b) || pairs.has(b + "|" + a);
    const ensurePair = (a, b) => { if (!hasPair(a, b)) { post(86, `Comparing proteins for orientation: ${G[a].label} vs ${G[b].label}`); pairs.set(a + "|" + b, rbh(G[a], G[b], idx, opts, () => {})); } };
    const pos = k => orderKeys.indexOf(k), ir = pos(refKey);
    for (const k of orderKeys) if (G[k].contigs.length > 1) rotLog.push(`${G[k].label}: draft genome (${G[k].contigs.length} contigs), kept as uploaded`);
    const complete = orderKeys.filter(k => G[k].contigs.length === 1).sort((x, y) => Math.abs(pos(x) - ir) - Math.abs(pos(y) - ir));
    const done = [], fmtMb = v => (v / 1e6).toFixed(2);
    for (const k of complete) {
      const X = G[k], first = done.length === 0;
      let gi = findDnaA(X), flip = gi >= 0 && X.genes[gi].strand === -1, how = "dnaA";
      if (gi < 0 && !first) {
        const src = done.filter(j => hasPair(j, k)).sort((x, y) => Math.abs(pos(x) - pos(k)) - Math.abs(pos(y) - pos(k)))[0] || done[0];
        ensurePair(src, k);
        const S = G[src], an = getPair(src, k);
        // orientation from the majority of partner pairs (a single gene can sit in an inversion)
        let same = 0, opp = 0; for (const x of an) { if (X.genes[x.b].strand === S.genes[x.a].strand) same++; else opp++; }
        const flipAll = opp > same;
        for (let t = 0; t < 40 && gi < 0; t++) {
          const p = an.find(x => x.a === t); if (!p) continue;
          gi = p.b; flip = flipAll;
          how = `the counterpart of ${S.genes[t].locus} (${t ? `the gene ${t} after the start` : "the first gene"} of ${S.label})`;
        }
      }
      if (gi < 0 && X.ori) { gi = atOri(X); flip = false; how = `the replication origin estimated from GC skew (${fmtMb(X.ori)} Mb; dnaA not identified)`; }
      if (gi < 0) { rotLog.push(`${X.label}: start not found, kept as uploaded`); continue; }
      remapPairs(k, rotateGenome(X, gi, flip));
      done.push(k);
      const note = first && k !== refKey ? ` (orientation anchor, because the reference ${G[refKey].label} is a draft)` : "";
      rotLog.push(`${X.label}: rotated to start at ${how}${flip ? ", reverse-complemented to match" : ""}${note}`);
    }
  }
  post(88, "Chaining collinear blocks");
  // adjacent pairs for drawing
  const adj = [];
  for (let i = 0; i + 1 < orderKeys.length; i++) {
    const a = orderKeys[i], b = orderKeys[i + 1], an = getPair(a, b);
    const blocks = chainBlocks(G[a], G[b], an, opts);
    adj.push({ a, b, anchors: an, blocks });
  }
  // reference comparisons for partners, categories, regions, stats
  const ref = G[refKey], vs = {};
  for (const X of others) {
    const an = getPair(refKey, X), blocks = chainBlocks(ref, G[X], an, opts);
    const pRef = new Int32Array(ref.genes.length).fill(-2), iRef = new Float32Array(ref.genes.length), sRef = new Int8Array(ref.genes.length);
    const pX = new Int32Array(G[X].genes.length).fill(-2), iX = new Float32Array(G[X].genes.length), sX = new Int8Array(G[X].genes.length);
    for (const x of an) { pRef[x.a] = x.b; iRef[x.a] = x.idy; sRef[x.a] = x.block >= 0 ? 1 : 0; pX[x.b] = x.a; iX[x.b] = x.idy; sX[x.b] = x.block >= 0 ? 1 : 0; }
    const nC = ref.genes.filter(g => g.type === "C").length, nXC = G[X].genes.filter(g => g.type === "C").length;
    const inBlk = an.filter(x => x.block >= 0).length;
    vs[X] = {
      pRef: Array.from(pRef), iRef: Array.from(iRef, v => Math.round(v * 1000) / 10), sRef: Array.from(sRef),
      pX: Array.from(pX), iX: Array.from(iX, v => Math.round(v * 1000) / 10), sX: Array.from(sX),
      blocks: blocks.map(b => [b.aS, b.aE, b.bS, b.bE, b.dir, b.n, Math.round(b.idy * 1000) / 10]),
      stats: { anchors: an.length, inBlocks: inBlk, blocks: blocks.length, inverted: blocks.filter(b => b.dir < 0).length,
               invBp: union(blocks.filter(b => b.dir < 0).map(b => [b.aS, b.aE])),
               refCov: union(blocks.map(b => [b.aS, b.aE])) / ref.len * 100, xCov: union(blocks.map(b => [b.bS, b.bE])) / G[X].len * 100,
               meanIdy: an.length ? an.reduce((s, x) => s + x.idy, 0) / an.length * 100 : 0,
               refCds: nC, refWith: an.length, xCds: nXC }
    };
  }
  // categories
  const refOnly = ref.label + " only", cats = [], catCounts = {};
  ref.genes.forEach((g, i) => {
    const pres = others.filter(X => vs[X].pRef[i] !== -2);
    const c = pres.length === others.length ? (others.length ? `core (all ${orderKeys.length})` : "all") : !pres.length ? refOnly :
      ref.label + " + " + pres.map(X => G[X].label).join(" + ") + " only";
    cats.push(c); if (g.type === "C") catCounts[c] = (catCounts[c] || 0) + 1;
  });
  const regions = {}, regionSets = [];
  const runs = (genes, absent) => {
    const out = []; let cur = [];
    genes.forEach((g, i) => { if (g.type === "C" && absent[i]) cur.push(i); else if (g.type === "C" && cur.length) { out.push(cur); cur = []; } });
    if (cur.length) out.push(cur);
    return out.map(r => ({ s: genes[r[0]].s, e: genes[r[r.length - 1]].e, g: r })).filter(r => r.g.length >= 2 || r.e - r.s + 1 >= 2000);
  };
  if (others.length) { regions.ref_only = runs(ref.genes, cats.map(c => c === refOnly)); regionSets.push(["ref_only", `${ref.label} only (no counterpart in any other genome)`, refKey]); }
  for (const X of others) {
    regions["ref_not_" + X] = runs(ref.genes, vs[X].pRef.map(p => p === -2));
    regions[X + "_not_ref"] = runs(G[X].genes, vs[X].pX.map(p => p === -2));
    regionSets.push(["ref_not_" + X, `${ref.label} genes without a counterpart in ${G[X].label}`, refKey]);
    regionSets.push([X + "_not_ref", `${G[X].label} genes without a counterpart in ${ref.label}`, X]);
  }
  post(96, "Preparing the view");
  const pack = g => ({ label: g.label, org: g.org, key: g.key, len: g.len, gc: Math.round(g.gc * 100) / 100, contigs: g.contigs, genesFrom: g.genesFrom, notes: g.notes || [],
    genes: g.genes.map(x => [x.s, x.e, x.strand, x.type, x.locus, x.name, x.product.slice(0, 160)]) });
  return {
    order: orderKeys, ref: refKey, genomes: Object.fromEntries(orderKeys.map(k => [k, pack(G[k])])),
    adj: adj.map(p => ({ a: p.a, b: p.b, anchors: p.anchors.map(x => [x.a, x.b, Math.round(x.idy * 1000) / 10, x.block]),
                         blocks: p.blocks.map(b => [b.aS, b.aE, b.bS, b.bE, b.dir, b.n, Math.round(b.idy * 1000) / 10]) })),
    vs, cats, catCounts, refOnly, regions, regionSets, rotLog, opts
  };
}

// ------------------------------------------------------------------ simulated example genomes
function makeExample(NG) {
  NG = NG || 420;
  let seed = 7; const rnd = () => { seed = (seed + 0x6D2B79F5) | 0; let t = Math.imul(seed ^ (seed >>> 15), 1 | seed); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  const pick = a => a[Math.floor(rnd() * a.length)];
  const AAW = "AAAAAAAALLLLLLLLLLGGGGGGGVVVVVVVEEEEEESSSSSSIIIIIIKKKKKRRRRRDDDDDTTTTTPPPPNNNNQQQQFFFFYYYMMHHCW";
  const COD = {}; for (let c = 0; c < 64; c++) { const a = CODE[c]; (COD[a] = COD[a] || []).push(c); }
  const NTS = "ACGT", cs = c => NTS[c >> 4] + NTS[(c >> 2) & 3] + NTS[c & 3];
  const PRODUCTS = ["ABC transporter ATP-binding protein", "Type IV pilus assembly protein PilB", "flagellar motor switch protein FliM", "outer membrane protein assembly factor",
    "peptidoglycan endopeptidase", "TonB-dependent receptor", "sensor histidine kinase", "response regulator", "DNA gyrase subunit A", "RNA polymerase sigma factor",
    "50S ribosomal protein L2", "30S ribosomal protein S7", "glycosyltransferase", "methyl-accepting chemotaxis protein", "serine protease", "lipoprotein",
    "hypothetical protein", "hypothetical protein", "hypothetical protein", "hypothetical protein", "transcriptional regulator", "thioredoxin", "alpha/beta hydrolase"];
  const NAMES = { "Type IV pilus assembly protein PilB": "pilB", "flagellar motor switch protein FliM": "fliM", "DNA gyrase subunit A": "gyrA" };
  const newGene = () => { const L = 120 + Math.floor(rnd() * 420); let p = "M"; for (let i = 1; i < L; i++) p += pick(AAW); const product = pick(PRODUCTS); return { p, product, name: NAMES[product] || "", strand: rnd() < 0.5 ? 1 : -1 }; };
  const base = [{ p: "M" + Array.from({ length: 460 }, () => pick(AAW)).join("").slice(1), product: "chromosomal replication initiator protein DnaA", name: "dnaA", strand: 1 }];
  for (let i = 1; i < NG; i++) base.push(newGene());
  const mutate = (genes, rate) => genes.map(g => ({ ...g, p: Array.from(g.p, (c, i) => i > 0 && rnd() < rate ? pick(AAW) : c).join("") }));
  const invert = (gs, a, b) => [...gs.slice(0, a), ...gs.slice(a, b).reverse().map(g => ({ ...g, strand: -g.strand })), ...gs.slice(b)];
  const move = (gs, a, b, to) => { const seg = gs.slice(a, b), rest = [...gs.slice(0, a), ...gs.slice(b)]; return [...rest.slice(0, to), ...seg, ...rest.slice(to)]; };
  const island = n => Array.from({ length: n }, newGene);
  const toGenome = (key, label, gs, prefix) => {
    const parts = [], genes = []; let pos = 0;
    gs.forEach((g, i) => {
      const ig = 40 + Math.floor(rnd() * 160); let s = ""; for (let t = 0; t < ig; t++) s += NTS[Math.floor(rnd() * 4)]; parts.push(s); pos += ig;
      let nt = ""; for (const a of g.p) nt += cs(pick(COD[a])); nt += cs(pick(COD["*"]));
      if (g.strand < 0) nt = revcomp(nt);
      parts.push(nt); genes.push({ s: pos + 1, e: pos + nt.length, strand: g.strand, type: "C", locus: `${prefix}_${String((i + 1) * 5).padStart(5, "0")}`, name: g.name, product: g.product, prot: g.p }); pos += nt.length;
    });
    const seq = parts.join(""); let gc = 0; for (const c of seq) if (c === "G" || c === "C") gc++;
    return { key, label, org: label, seq, len: seq.length, gc: 100 * gc / seq.length, contigs: [[1, seq.length, key]], genes, genesFrom: "simulated annotation" };
  };
  const A = base;
  let B = mutate(A, 0.10); B = invert(B, 120, 160); B = [...B.slice(0, 300), ...island(14), ...B.slice(300)];
  let C = mutate(A, 0.32); C = invert(C, 60, 140); C = move(C, 250, 290, 330); C = [...C.slice(0, 200), ...island(10), ...C.slice(200)];
  let D = mutate(A, 0.48); D = invert(D, 150, 290); D = [...D.slice(0, 30), ...D.slice(70)]; D = [...D.slice(0, 300), ...island(9), ...D.slice(300)];
  const A2 = [...A.slice(0, 360), ...island(8), ...A.slice(360)];
  return [toGenome("G2", "Example B", B, "EXB"), toGenome("G1", "Example A", A2, "EXA"), toGenome("G3", "Example C", C, "EXC"), toGenome("G4", "Example D", D, "EXD")];
}

// ------------------------------------------------------------------ worker entry
function handle(msg, post) {
  const opts = Object.assign({ k: 4, minId: 30, minCov: 50, minShared: 3, maxOcc: 80, maxSkip: 8, maxGapKb: 20, minGenes: 3, rotate: true, minOrf: 300 }, msg.opts || {});
  const prog = (pct, m) => post({ type: "progress", pct, msg: m });
  try {
    let genomes, order, ref;
    if (msg.cmd === "example") {
      prog(3, "Simulating example genomes");
      genomes = makeExample(); order = genomes.map(g => g.key); ref = "G1";
    } else {
      genomes = msg.genomes.map((g, i) => { prog(2 + 8 * i / msg.genomes.length, `Reading ${g.label || "genome " + (i + 1)}`); return buildGenome({ ...g, key: "G" + (i + 1) }, opts); });
      order = msg.order.map(i => "G" + (i + 1)); ref = "G" + (msg.ref + 1);
      genomes.forEach(g => { if (g.genes.filter(x => x.type === "C").length < 10) throw new Error(`${g.label}: fewer than 10 protein-coding genes found. Check the file format.`); });
    }
    const t0 = Date.now();
    const result = analyse(genomes, order, ref, opts, prog);
    result.seconds = (Date.now() - t0) / 1000; result.example = msg.cmd === "example";
    post({ type: "done", result });
  } catch (e) { post({ type: "error", msg: e.message || String(e) }); }
}
root.SyntenyEngine = { handle, parseGenbank, parseGff, parseFasta, predictOrfs, translate, swBanded, encodeProt, makeExample, analyse, buildGenome };
if (typeof self !== "undefined" && typeof self.postMessage === "function" && typeof window === "undefined") {
  self.onmessage = ev => handle(ev.data, m => self.postMessage(m));
}
})(typeof self !== "undefined" ? self : globalThis);
