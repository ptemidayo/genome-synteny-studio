# Published-genome comparison (all five tools)

Results of `real_genome_agreement.py` on the 18 published genome pairs of `real_pairs_accessions.tsv`
(the *Bdellovibrio*-group genomes annotated with `annotate_bdello.sh`; others with their NCBI RefSeq annotation),
with Genome Synteny Studio, MCScanX + DIAMOND, MUMmer 3.23 nucmer and promer, and progressiveMauve
(snapshot 2015-02-13). Run on native Linux x86-64 (2 CPU cores), one thread per tool, because progressiveMauve
crashes under Windows Subsystem for Linux.

- `pairs.tsv` - set id, reference and query
- `coverage.tsv` - per pair and tool: run time, peak memory, fraction of the reference mapped, inverted fraction
- `agreement.tsv`, `agreement_heatmap.png/.svg` - fraction of positions mapped by either tool that both map to the same strand within 5 kb
- `mauve_backbones.tar.gz` - progressiveMauve backbone files

Genomes are compared as deposited (no rotation), so a chromosome deposited on the opposite strand shows as
an almost completely inverted pair (HD100 vs kdesi).
