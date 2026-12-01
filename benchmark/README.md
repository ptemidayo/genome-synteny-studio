# Benchmark

Scripts to evaluate Genome Synteny Studio against established synteny tools, as needed for a
software publication. Everything here runs from the command line (Linux, macOS or WSL) and uses
the same alignment engine as the web page (`../src/engine.js`) through `../cli/gss_cli.js`.

## What is measured

| Analysis | Script | Answers |
| --- | --- | --- |
| Simulated genomes with known rearrangements | `simulate_genomes.py`, `run_benchmark.py`, `plot_benchmark.py` | How accurately does each tool recover breakpoints, inversions and the true position of each region as amino-acid divergence increases? |
| Published genome pairs | `fetch_ncbi_genomes.sh`, `real_genome_agreement.py` | Do the tools agree on real genomes? How much of each genome does each tool cover? |
| Orientation | `orientation_test.js` | Are rotated and reverse-complemented chromosomes restored to the reference start and strand? How close is the GC-skew origin to *dnaA*? |
| Gene prediction for FASTA-only input | `orf_accuracy.js` | How well do the built-in open reading frames match a reference annotation? |
| Run time and memory | `runtime_scaling.py` (+ timings in every benchmark run) | How do time and memory grow from 2 to 5 genomes? |

Tools compared: Genome Synteny Studio (with annotation, and FASTA only), MUMmer 3.23 `nucmer`
and `promer` (followed by `delta-filter -r -q`, the best alignment at each position of each genome; the
one-to-one filter `-1` discards overlapping alignments in different reading frames and leaves holes in promer output), progressiveMauve (backbone file), and MCScanX
with DIAMOND all-against-all searches. Each tool runs with its documented defaults.

## Install

```bash
bash install_benchmark_tools.sh      # conda environments: bench, mummer3, pmauve, mcscanx, datasets
```

## Quick start (simulated benchmark, one command)

Make a list of complete, annotated chromosomes to use as base genomes (several, with different
G+C content and size, are better than one):

```
# bases.tsv  (tab-separated: name, FASTA, GFF3)
LBG2026   /path/LBG2026.fna   /path/LBG2026.gff3
```

```bash
bash run_all.sh bases.tsv bench_out quick     # pipeline check, minutes per base genome
bash run_all.sh bases.tsv bench_out full      # the analysis for the paper, several hours
```

Outputs: `bench_out/figures/benchmark_accuracy.png` (accuracy against divergence),
`bench_out/figures/summary_table.tsv` (mean ± SD per tool and divergence), `bench_out/results/scores.tsv`
(every run), `orientation.tsv`, `orientation.origin.tsv`, `orf_accuracy.tsv` and `runtime_scaling.tsv`.

No genome at hand? `node make_test_base.js test_base` writes a synthetic annotated chromosome
for checking that the pipeline runs. Do not use it for the paper: its proteins are random
sequences without real composition or gene families.

## Simulation model

`simulate_genomes.py` derives each query genome from a base chromosome by

1. changing the amino acid of each codon with probability *d* (the divergence level), never
   creating a stop codon, plus synonymous changes (rate 1.5 *d*, at most 0.6 per codon) and
   intergenic substitutions (rate *d*, at most 0.45 per base); codons shared by overlapping
   genes are left unchanged. New amino acids, codons and bases are drawn from the base genome's
   own amino-acid, codon-usage and intergenic base frequencies (F81-style for synonymous and
   intergenic changes), so simulated relatives keep the base genome's G+C content and codon bias
   (e.g. 66.4 % → 66.1 % G+C at 50 % divergence). `--uniform` restores uniform draws, used in
   version 1.1, under which G+C drifts towards 50 %;
2. applying, in random order, 4 inversions and 2 translocations (5–300 kb), 3 deletions
   (5–40 kb) and 3 inserted islands of random sequence (10–60 kb). Every breakpoint is moved to
   the nearest intergenic position, so no gene is cut and every gene keeps its locus tag.

The truth tables record where every query segment comes from. Collinear truth blocks are
formed by joining segments that stay in order across deletions and insertions; their ends are
the true breakpoints. All counts and lengths are options of the script.

## Metrics

- **Breakpoints.** A tool's blocks are joined when they are adjacent, on the same strand and
  continue in the query (gap ≤ 100 kb, to bridge islands and deletions); blocks under 5 kb are
  dropped. Block ends closer than 5 kb count as one breakpoint. Predicted and true breakpoints
  are matched one to one within 5 kb; we report recall, precision and F1.
- **Mapping sensitivity.** Every 1 kb along the protein-coding part of the reference, the
  position is mapped through the tool's finest alignment units (MUMmer alignments, Mauve
  backbone segments, or gene pairs for Genome Synteny Studio and MCScanX). It counts as correct
  when the strand is right and the query position is within 5 kb of the truth. Coding positions
  are used because gene-based tools do not align intergenic DNA by design.
- **Inversion recall.** A true inverted block (≥ 5 kb) is recovered when at least half of its
  positions are mapped correctly on the reverse strand.
- **Gene partners** (gene-based tools with annotation): a pair is correct when both genes carry
  the same locus tag; recall is out of reference genes still present in the query.
- **Run time and peak memory** of each tool run (single thread).

Tolerances and thresholds are options of `run_benchmark.py` (`--tol`, `--max-gap`,
`--min-block`, `--step`); report any change in the paper.

## Published genomes

```bash
# real_pairs_accessions.tsv: set_id, reference, query (tab-separated, no header, # = comment).
# Each genome is an NCBI accession or a path to a local GFF3 with ##FASTA (e.g. from Bakta).
conda run -n datasets bash fetch_ncbi_genomes.sh real_pairs_accessions.tsv genomes > pairs.tsv
python3 real_genome_agreement.py --pairs pairs.tsv --out real
```

`real_pairs_accessions.tsv` lists the pairs used in the paper: published pairs from
near-identical (*M. tuberculosis* vs *M. bovis*) to different orders (*E. coli* vs
*P. aeruginosa*, a negative control), including documented rearrangements (*Salmonella* Typhi,
*Yersinia pestis*) and a divergent but collinear pair (*Buchnera*), plus two pairs with the
Bdellovibrionota genomes (annotated with `annotate_bdello.sh`, as several are deposited without an assembly accession). Check the organism names in `pairs.tsv` after download.

Choose sets that span relatedness: strains of one species, species of one genus, and genera of
one family. Include at least one pair with a well-documented rearrangement. Genomes are joined
into one sequence each (contigs largest first) so every tool works in the same coordinates.
`agreement.tsv` gives, for each pair of tools, the fraction of reference positions mapped by
either tool on which both agree.

## Reproducibility

Every script takes a `--seed` or is deterministic. Record the versions of all tools
(`conda list -n <env>`) and archive the `bench_out` folder (without the large simulated FASTA
files, which the seed regenerates) with the paper.
