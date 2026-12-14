# ICMM

Scripts for gene-expression, enhancer, karyotype, and chromosome-level analyses. The repository contains standalone R scripts and a separate example Snakemake workflow; it is not a single end-to-end pipeline.

## Repository contents

| File | Purpose |
| --- | --- |
| `DESeq2_pp.R` | Builds a DESeq2 dataset from four count tables, compares control and translocation samples, and explores differential expression with plots and result tables. |
| `GO_terms_KEGG.R` | Sets up the same differential-expression comparison and performs GO and KEGG enrichment analyses. |
| `Genehancers.R` | Filters a GeneHancer table to enhancer–gene links for a supplied gene list. |
| `Karyos_matcher_circos_plotter.R` | Matches karyotype cytobands to a cytoband database and plots breakpoint links and TAD coordinates with RCircos. |
| `Snakefile` | A standalone Snakemake example for mapping reads and calling variants. Its example inputs are not included, and it is separate from the R analyses. |

## Requirements

The R scripts require R and the packages they load:

- `DESeq2_pp.R`: `DESeq2`, `ggplot2`, `dplyr`, `pheatmap`, `RColorBrewer`, and `BiocParallel`.
- `GO_terms_KEGG.R`: `DESeq2`, `gage`, `gageData`, `pathview`, `biomaRt`, and `limma`.
- `Genehancers.R`: `stringr`, `dplyr`, `data.table`, and `reshape2`.
- `Karyos_matcher_circos_plotter.R`: `stringr` and `RCircos`, including the `UCSC.HG19.Human.CytoBandIdeogram` data used by the script.

Install Bioconductor packages with Bioconductor’s package manager. The scripts do not pin package versions. `Genehancers.R` uses older `dplyr` verbs that may need updating for current releases.

To run the example `Snakefile`, use a Unix-like environment with Snakemake, BWA, SAMtools, and BCFtools available on `PATH`.

## Input data and configuration

Input datasets are not included. Before running a script, inspect its input filenames and paths and change the working directory or relative paths to match your local files.

| Script | Expected inputs and configuration |
| --- | --- |
| `DESeq2_pp.R` | `control_H132_counts_simple.txt`, `control_H268_counts_simple.txt`, `control_H16952_counts_simple.txt`, and `control_H17002_counts_simple.txt`. The script assigns these to two control and two translocation samples. |
| `GO_terms_KEGG.R` | The same four count tables. Enrichment uses external annotation resources. The script expects a `GO/` directory for output files. |
| `Genehancers.R` | `genehancer.csv` with the expected attributes and coordinate columns, and `cneTAD_target_genes.csv` with gene IDs in its fourth column. |
| `Karyos_matcher_circos_plotter.R` | `merged_db.bed`, `juanma_controls.txt`, `juanma_affected.txt`, and the TAD coordinate file referenced in the script. Its working directory and relative TAD path must be configured locally. |
| `Snakefile` | `data/genome.fa` and `data/samples/A.fastq`, `B.fastq`, and `C.fastq`. These example files are not included. |

Several scripts contain machine-specific paths or fixed sample names. Review those settings and verify the input formats before running. The scripts are independent and do not provide a shared command-line interface.

## Running the scripts

After configuring a script’s paths and supplying its inputs, run it with R, for example:
