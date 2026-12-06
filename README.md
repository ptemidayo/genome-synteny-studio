# Genome Synteny Studio

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24727584.svg)](https://doi.org/10.5281/zenodo.24727584)

**Open the tool: https://elufisantemidayo.com/genome-synteny-studio/**

Genome Synteny Studio is a browser-based tool for comparing gene order (synteny) between two to five bacterial genomes. Upload your genomes, press one button, and get an interactive, Mauve-style synteny view with publication figures and tables.

- **Nothing to install.** It runs in any modern browser (Chrome, Edge, Firefox, Safari) on Windows, macOS or Linux.
- **Your data stay private.** All computation happens on your own computer; files are never uploaded to a server.
- **Works between distant genomes.** Genomes are compared at the protein level, which stays sensitive where whole-genome DNA alignment (for example progressiveMauve) fails or crashes.

## Input

For each genome (up to five), any of:

| Input | Notes |
|---|---|
| GenBank (`.gbk`, `.gbff`) | sequence and annotation in one file |
| FASTA + GFF3 | e.g. from Bakta, Prokka, PGAP or NCBI Datasets; sequence names must match |
| GFF3 with a `##FASTA` section | e.g. Bakta or Prokka `.gff3` |
| FASTA only | genes are predicted by a built-in self-trained gene finder (an annotation, e.g. from Bakta, is still more accurate) |

Gzipped files (`.gz`) are accepted. Draft assemblies are drawn as concatenated contigs (largest first).

## Output

- Interactive view: zoom from whole genomes down to individual genes, click genes to see their partners in the other genomes, search genes, and browse genome-specific regions.
- Figures: PNG at 300 or 600 dpi, or vector SVG (7 inches wide).
- Tables (CSV): gene partners with amino-acid identity, collinear blocks with orientation, and genome-specific regions; a summary text file.
- A self-contained HTML results file that reopens offline and can be shared with colleagues.
- A Methods paragraph describing the run and its settings.

## Method

1. Protein-coding genes are taken from the annotation. For a FASTA without annotation, a self-trained gene finder predicts them: open reading frames of at least 300 bp are scored with a codon-pair model learned from the genome itself (coding frame against the other frames and the opposite strand) and the best non-overlapping ones are kept, moving to a later start codon where a frame overlaps a neighbouring gene. Against Bakta annotations it found 93–98 % of genes with 97–99 % precision on genomes of 50–66 % G+C.
2. Complete single-contig chromosomes are rotated to start at *dnaA* (found by annotation or as the reciprocal best hit of the reference *dnaA*). When the reference has no annotated *dnaA* (e.g. FASTA-only input), it starts at the replication origin estimated from the cumulative GC skew, and every other chromosome is rotated to the partner of the reference's first gene and reverse-complemented if it was deposited on the opposite strand. This prevents a whole-genome strand flip from being reported as inversions.
3. For each pair of genomes, candidate protein pairs sharing at least three exact 4-residue words are aligned by banded Smith–Waterman local alignment (BLOSUM62; gap open 11, extension 1).
4. Pairs with ≥ 30% amino-acid identity over ≥ 50% of both proteins that are each other's best hit (reciprocal best hits) become anchors.
5. Anchors are chained in gene order into collinear blocks (≤ 8 intervening genes, ≤ 20 kb gaps, ≥ 3 anchors per block). A block whose gene order is reversed in the second genome is an inversion.
6. Ribbons connect neighbouring tracks and are coloured by position on the reference genome. Every genome is also compared directly with the reference for gene partners, gene categories and genome-specific regions (≥ 2 genes or ≥ 2 kb without a reciprocal best hit).

All thresholds can be changed under *Alignment settings*.

**Limitations.** Partners are reciprocal best hits, not a formal orthology analysis (use OrthoFinder or similar for that). Intergenic and non-coding sequence is not aligned. The built-in gene finder is less accurate than a dedicated annotation pipeline, particularly for G+C-rich genomes, and does not predict genes shorter than 300 bp. Runtime and memory depend on your computer; five genomes of about 4,000 genes take three to four minutes on a typical laptop.

## Example data

`example_data/` holds four simulated genomes in the different input formats (GenBank, FASTA + GFF3 in three contigs, GFF3 with `##FASTA`, FASTA only) with a known inversion, translocation, deletion and genomic islands. The tool also shows a built-in simulated example when it opens.

## Running offline

Download `index.html` and open it in a browser. It contains the whole tool and needs no internet connection (fonts fall back to system fonts).

## Building from source

`index.html` is built from `src/app_template.html` (interface) and `src/engine.js` (alignment engine, run in a Web Worker):

```bash
python3 src/build.py          # writes index.html
node -e "require('./src/engine.js')"   # the engine also loads in Node.js for testing
```

## Command-line version

`cli/gss_cli.js` runs the same engine from the command line (Node.js 16 or later), for scripted or large-scale use:

```bash
node cli/gss_cli.js --out results --ref 1 \
    --genome "Strain A" a.fna a.gff3 --genome "Strain B" b.gbk
```

It writes collinear blocks, gene partners and gene-pair anchors as TSV files, plus a summary.

## Benchmark

`benchmark/` contains the scripts used to evaluate the tool against progressiveMauve, MUMmer and MCScanX on simulated genomes with known rearrangements and on published genomes, plus orientation, gene-prediction and run-time tests. See [benchmark/README.md](benchmark/README.md).

## Citation

If you use Genome Synteny Studio in your work, please cite:

> Elufisan, T. (2026). Genome Synteny Studio: browser-based protein-level synteny analysis of bacterial genomes (version 1.2). Zenodo. https://doi.org/10.5281/zenodo.24727584

See `CITATION.cff`.

## Issues and suggestions

Please open an issue on GitHub: https://github.com/ptemidayo/genome-synteny-studio/issues

## License

MIT; see `LICENSE`.
