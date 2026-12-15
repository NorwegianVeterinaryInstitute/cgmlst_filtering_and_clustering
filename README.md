# cgMLST filtering and clustering

Galaxy wrapper for filtering and clustering ChewBBACA cgMLST allele call results.

## Overview

This tool processes a ChewBBACA allele profile matrix, such as a `results_alleles.tsv` file. It removes samples with too many missing allele calls, calculates pairwise distances, and generates a clustering tree.

The tool produces:

- A Gower dissimilarity matrix
- A pairwise Hamming distance table
- A Newick tree

The clustering can be performed using either:

- Single-linkage hierarchical clustering
- Neighbor joining

## Input

Two tab-delimited ChewBBACA allele call result files are required:

- `--hashed-input`: the hashed allele calls (invalid calls marked `-`), used for missing alleles, Hamming distances and clustering.
- `--results-input`: the regular allele calls (`results_alleles.tsv`), used to count `INF-` calls per isolate.

Isolates are matched between the two files on `FILE`.

Besides the dissimilarity matrix, Hamming distances and tree, the script writes `--isolate-summary` (default `isolate_summary.tsv`) and `--removed-assemblies` (default `removed_assemblies.tsv`).

The file is expected to contain a column named:

```text
FILE
