# Analyses that answer the review observations

Run from `benchmark/` in WSL. Environments as in `install_benchmark_tools.sh`
(`bench`, `mummer3`, `pmauve`, `mcscanx`, `datasets`). Each step says what it produces and where
the result goes in the manuscript.

## 1. MCScanX with sensitive DIAMOND (fairness of the comparison)

The tool `mcscanx_sens` runs DIAMOND with `--more-sensitive`; `mcscanx` keeps the default mode.
Only the new tool is run; earlier results are reused from the same output folder.

```bash
# simulations (same simulated genomes as the paper)
conda run -n bench python3 run_benchmark.py --sim bench_out/sim --out bench_out/results --tools mcscanx_sens
conda run -n bench python3 plot_benchmark.py --scores bench_out/results/scores.tsv --out bench_out/figures
# published pairs
conda run -n bench python3 real_genome_agreement.py --pairs pairs.tsv --out real_out --tools gss,mcscanx,mcscanx_sens
```
Manuscript: add the column to Table 2 and Table 3; state in Methods that MCScanX was run with
DIAMOND in both its default and `--more-sensitive` modes; update the Abstract numbers at 50 %.

## 2. Held-out simulations (the engine was revised on these simulations)

New simulated genomes from a different random seed, scored with the frozen version 1.2:

```bash
SEED=2027 TOOLS=gss,gss_fasta,mcscanx,mcscanx_sens,promer,nucmer bash run_all.sh bases.tsv heldout_out full
```
Add a held-out base genome to `bases.tsv` that was never used during development (a complete,
annotated chromosome, ideally above 60 % G+C). progressiveMauve must run on the native Linux
computer, as before (`TOOLS=mauve`).
Manuscript: report the held-out results (Table S, or replace Table 2), and state which genomes and
seed were used during development.

## 3. Gene finder on genomes not used during its development

```bash
conda run -n datasets bash heldout_genefinder.sh genefinder_out
```
Eight NCBI reference genomes, 29–72 % G+C (list in the script; edit to taste).
Manuscript: report sensitivity and precision for these genomes next to LBG2026, HD100 and ASS1;
then the Limitations bullet on ASS1 can say the gene finder was tested on independent genomes.

## 4. Case study with HD100 as reference + dnaA table (orientation)

```bash
# genomes.tsv: label, FASTA, Bakta GFF3; HD100 first
FASTA_ONLY=1 bash case_study_hd100.sh genomes.tsv case_hd100
```
Produces `case_hd100/dnaA_table.tsv` (dnaA position and strand of each deposit, and how each was
rotated or reverse-complemented relative to HD100) and `table4_hd100.tsv`.
Manuscript: new Table (dnaA position/strand per deposit); state orientation relative to HD100;
redo Table 4 and Figure 3 with HD100 as reference (Bd5 can remain as kdesi's closest relative).

## 5. Is the ~670-kb kdesi rearrangement real or a scaffolding join?

```bash
# reads of kdesi (SRA SRR41874638)
conda create -y -n reads -c bioconda -c conda-forge sra-tools minimap2 samtools
conda run -n reads fasterq-dump --split-files -e 4 SRR41874638
conda run -n reads bash -c "minimap2 -ax sr -t 4 kdesi.fna SRR41874638_1.fastq SRR41874638_2.fastq | samtools sort -@2 -o kdesi_reads.bam - && samtools index kdesi_reads.bam"
# junctions between collinear blocks, in the deposited coordinates of kdesi
conda run -n reads python3 breakpoint_support.py --blocks case_hd100/as_deposited/blocks.tsv \
    --query kdesi --ref-genome HD100 --fasta kdesi.fna --bam kdesi_reads.bam --min-gap 20000 > kdesi_junctions.tsv
```
(For the comparison with Bd5 as in the paper, run `gss_cli.js --no-rotate` with Bd5 first and use
`--ref-genome Bd5`.) A junction that no read pair spans, or that sits on a run of N, is a join made
during scaffolding. Manuscript: report the result in the case study; if the junctions are joins,
describe the 670-kb segment as an assembly artefact that the synteny view revealed.

## 6. "No data upload"

Open the tool page in Chrome, press F12, open the Network tab, tick "Preserve log", clear it, load
the genomes and run an analysis. Only the page's own files should appear; no request should carry
sequence data (check the Size column and any POST requests). Then switch the computer offline
(or DevTools > Network > Offline), reload from disk (`index.html` from the repository) and run the
analysis again. Manuscript: say the page works offline and that no sequence is sent to a server.

## 7. NCBI counts for the Introduction

```bash
conda run -n datasets bash ncbi_counts.sh
```

## 8. Run time on the page

The page and README now say three to four minutes for five genomes (paper: 223 s for five
3.8-Mb genomes). Redeploy `index.html` to the website.
