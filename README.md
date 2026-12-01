# CheckM

[![version status](https://img.shields.io/pypi/v/checkm-genome.svg?cacheSeconds=3600)](https://pypi.python.org/pypi/checkm-genome)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/checkm-genome.svg?color=green&cacheSeconds=3600)](https://anaconda.org/bioconda/checkm-genome)
[![Downloads](https://pepy.tech/badge/checkm-genome/month)](https://pepy.tech/project/checkm-genome)
[![BioConda Install](https://img.shields.io/conda/dn/bioconda/checkm-genome.svg?style=flag&label=BioConda%20install&cacheSeconds=3600)](https://anaconda.org/bioconda/checkm-genome)

> [!IMPORTANT]
> CheckM v1.4.0 was released on November 22, 2026. It is 43% faster and requires 71% less memory than v1.2.10. See the [performance results](https://ecogenomics.github.io/CheckM/performance.html).

## CheckM ≥v1.3.x changes

CheckM ≥v1.3 gives the same completeness and contamination estimates as v1.2.8 to v1.2.10, but is faster and uses less memory and disk space. Bug fixes in v1.2.8 slightly changed the estimates of a few genomes (7 of 1,128 test genomes) compared with v1.2.7 and earlier; see [Quality estimate changes](https://ecogenomics.github.io/CheckM/quality_estimate_changes.html). CheckM ≥v1.3 also changes some arguments and outputs:

* **gPlace replaces pplacer:** genomes are placed in the reference tree with [gPlace](https://github.com/cmc-aau/gPlace), which gives the same placements as pplacer. pplacer and guppy are no longer required.
* **Performance:** on 1,000 genomes with 64 threads, `lineage_wf` in v1.4.0 is 43% faster than v1.2.10 and needs 71% less memory (47 to 14 GiB) and 73% less disk space (4.4 to 1.2 GB). See the [performance results](https://ecogenomics.github.io/CheckM/performance.html).
* **pyhmmer replaces the HMMER programs (v1.4.0):** HMMER is run through [pyhmmer](https://github.com/althonos/pyhmmer), which is installed with CheckM, so HMMER no longer needs to be installed. See [Migration to pyhmmer](https://ecogenomics.github.io/CheckM/pyhmmer_migration.html).
* **Results file:** `lineage_wf` and `taxonomy_wf` write their results to `quality_report.tsv` (the `qa -o 2 --tab_table` table) in the output directory, instead of printing a table.
* **Compressed output:** most output files are gzip-compressed (e.g., `lineage.ms.gz`). CheckM still reads the outputs of earlier versions.
* **Removed arguments:** `--reduced_tree` and `--pplacer_threads` (`tree`, `lineage_wf`), and `-f/--file` and `--tab_table` (`lineage_wf`, `taxonomy_wf`).
* **New arguments:** `--gplace_max_memory` limits the memory used by gPlace, and `--rm_tmp_files` removes intermediate files once a workflow has finished.
* CheckM v1.3 requires Python ≥ 3.11.

## CheckM v2 has been released

CheckM v2 has been released and can be found [here](https://github.com/chklovski/CheckM2). CheckM v1 (this repository) estimates genome completeness and contamination based on the presence or absence of marker genes, i.e., genes that are typically ubiquitous and single copy. In contrast, [CheckM v2](https://github.com/chklovski/CheckM2) uses machine learning models to estimate completeness and contamination. Our [assessment](https://www.nature.com/articles/s41592-023-01940-w) indicates CheckM v2 will be more accurate in general. However, you may consider running both CheckM v1 and v2 in some cases since these are independent methodologies for estimating genome quality. It can also be insightful to explore the marker genes that are missing in your genomes, especially if you have multiple related genomes and are interested in systematic loss of an otherwise ubiquitious gene. 

## Installing and using CheckM

Please see the CheckM documentation for installation instructions and usage details: https://ecogenomics.github.io/CheckM

## Bug Reports

Please report bugs through the GitHub issues system. 

Copyright © 2014 Donovan Parks, Connor Skennerton, Michael Imelfort. See LICENSE for further details.
