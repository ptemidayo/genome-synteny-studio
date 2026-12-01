# progressiveMauve results

`mauve_results.zip` holds progressiveMauve (bioconda `progressivemauve` snapshot_2015_02_13) runs on all
90 simulated genome pairs of the paper's benchmark (LBG2026, Bd5 and StenoASS1 bases; divergence 0-50%;
5 replicates; simulator seed 1). They were run on a native Linux x86-64 system because progressiveMauve
crashed (segmentation fault while building its sorted seed list) on every genome under WSL2. The simulated
genomes were confirmed identical by MD5 checksum.

Merge into a benchmark output folder and rescore:

```bash
unzip -o external_results/mauve_results.zip -d bench_out
python3 run_benchmark.py --sim bench_out/sim --out bench_out/results --score-only \
  --tools gss,gss_fasta,nucmer,promer,mauve,mcscanx
python3 plot_benchmark.py --scores bench_out/results/scores.tsv --out bench_out/figures
```

## runtime_scaling_laptop.tsv

Run time and peak memory for 2-5 genomes of 3.8 Mb (`runtime_scaling.py --level 20 --repeats 3`) on an Intel Core i5-1135G7 laptop (4 cores, 5.8 GB available to Windows Subsystem for Linux), with nothing else running.
