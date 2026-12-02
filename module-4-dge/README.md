# Module 4: Differential Gene Expression

RNA-seq workflow from raw reads to differentially expressed genes. The scripts in `scripts/` take paths as arguments, so they work on any dataset. The shell scripts are SLURM jobs; the R scripts run with `Rscript` anywhere DESeq2 is installed.

## Analyses

Both use GEO series [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) (human airway smooth muscle cells from four donor cell lines, Himes et al. 2014). Each folder is self-contained: its inputs, QC, counts and results.

| Folder | Comparison | Significant genes (padj < 0.05) |
|---|---|---|
| [`dexamethasone/`](dexamethasone/README.md) | dexamethasone vs untreated | 4,065 |
| [`albuterol/`](albuterol/README.md) | albuterol vs untreated | 17 |

## Progress

- [x] 1. Accessing the required data, in this case from the GEO database (`s1_prefetch_dump.sh`, verified with `s1b_check_fastq.sh`)
- [x] 2. Assessing the quality of the fastq files (`s2_quality_report.sh`)
- [x] 3. Indexing the genome (manual `STAR` command)
- [x] 4. Aligning the reads (`s3_star_align.sh`)
- [x] 5. Generating a counts table (`s4_create_counts.sh`)
- [x] 6. Generating a metadata table, and DESeq2 object (metadata by hand; DESeq2 object in `s5`/`s6`)
- [x] 7. Generating a PCA plot (`s5_pca_plot.R`)
- [x] 8. Performing DGE analysis on the DESeq2 object (`s6_dge_heatmap.R`)
- [x] 9. Adjusting the p-value to narrow down the hits (`s6_dge_heatmap.R`, `--padj`)
- [x] 10. Assigning gene symbols to Ensembl gene IDs (`s6_dge_heatmap.R`, `--orgdb`)
- [x] 11. Generating a heatmap and saving it (`s6_dge_heatmap.R`)

## Usage

Run every command from your working directory on the cluster. Each step feeds the next, so wait for a job to finish (`squeue -u $USER`) before submitting the following one. Bracketed arguments are optional, and the defaults are shown.

### 1. Download data: `s1_prefetch_dump.sh`

Downloads SRA runs with `prefetch` and converts them to FASTQ with `fasterq-dump`.

```bash
sbatch scripts/s1_prefetch_dump.sh [ACCESSIONS_FILE] [SRA_DIR] [FASTQ_DIR]
#                                   accessions.txt     sra_files  fastq_files
```

- `ACCESSIONS_FILE` has one run accession (SRR/ERR/DRR) per line. For a GEO series, get the run list from the SRA Run Selector.
- Paired-end runs produce `<run>_1.fastq` and `<run>_2.fastq`. Single-end runs produce `<run>.fastq`.
- Some paired-end runs also contain spots where only one mate has sequence. `fasterq-dump --split-3` writes those to `<run>.fastq` beside the pair files. Step 4 aligns the pairs only.

### 2. Quality control: `s2_quality_report.sh`

Runs FastQC on every FASTQ, then summarizes with MultiQC.

```bash
sbatch scripts/s2_quality_report.sh [FASTQ_DIR] [FASTQC_DIR] [MULTIQC_DIR]
#                                    fastq_files fastqc_reports multiqc_report
```

Open `multiqc_report/multiqc_report.html` to check read quality and adapter content.

### 3. Index the genome

There is no script for this step. Build the STAR index once per genome and annotation, for example:

```bash
STAR --runMode genomeGenerate --genomeDir GenomeDir \
  --genomeFastaFiles genome.fa --sjdbGTFfile annotation.gtf \
  --sjdbOverhang <read_length - 1> --runThreadN 8
```

The directory is then passed to step 4 as `GENOME_DIR`.

### 4. Align reads: `s3_star_align.sh`

Aligns each sample with STAR, producing a coordinate-sorted BAM and per-gene counts.

```bash
sbatch scripts/s3_star_align.sh SAMPLE_SHEET [GENOME_DIR] [FASTQ_DIR] [OUT_DIR]
#                                              GenomeDir   fastq_files aligned_output
```

`SAMPLE_SHEET` is tab-separated with no header, one sample per line: `sample_name<TAB>run1,run2,...`. Runs listed for a sample are merged into one alignment. Lines starting with `#` are ignored. See `scripts/samples.example.tsv`.

Each run is read as paired-end (`<run>_1.fastq` + `<run>_2.fastq`) or single-end (`<run>.fastq`, or `<run>_1.fastq` alone), matching what step 1 writes. All runs of one sample must be the same type, since STAR can't mix them in one alignment. Set `CONDA_ENV` or `STAR_RAM` to override the environment or the BAM-sorting memory.

The default `--mem=32G` suits small genomes such as *Drosophila*. A human index needs about 30 GB on its own, plus `STAR_RAM` for sorting, so request more at submission: `sbatch --mem=80G scripts/s3_star_align.sh ...`.

### 5. Counts table: `s4_create_counts.sh`

Runs `featureCounts` over all BAMs to build one gene-by-sample counts table.

```bash
sbatch scripts/s4_create_counts.sh ANNOTATION_GTF [BAM_DIR] [OUTPUT]
#                                                  aligned_output counts.txt
```

| Env var | Default | Meaning |
|---|---|---|
| `PAIRED` | `1` | `1` counts read pairs, `0` is single-end |
| `FC_STRAND` | `0` | `0` unstranded, `1` stranded, `2` reverse-stranded |
| `FC_FEATURE` | `exon` | feature type to count |
| `FC_ATTR` | `gene_id` | attribute used to group features |
| `CONDA_ENV` | course env | environment containing `featureCounts` |

Pass the same GTF used to build the index in step 3. Its chromosome names must match the genome FASTA: an Ensembl FASTA (`1`, `2`, ...) needs an Ensembl GTF, not a GENCODE one (`chr1`, `chr2`, ...). Example with overrides: `PAIRED=0 sbatch scripts/s4_create_counts.sh annotation.gtf`.

`counts.txt` can be large. The R scripts read it gzipped (`counts.txt.gz`) as well, which is how the analysis folders store it.

### 6. Metadata table

The R scripts need a `.csv` (or tab-separated) table with one row per sample. The sample column is named `sample` (otherwise the first column is used), and its values must match the sample names from the step 4 sample sheet. Other columns are sample variables:

```csv
sample,condition,type
untreated3,untreated,paired-end
treated1,treated,single-end
```

Counts columns missing from the metadata are ignored, so leaving out rows analyzes a subset.

### 7. PCA plot: `s5_pca_plot.R`

Filters low-count genes, applies a blind variance-stabilizing transformation, and plots PC1 vs PC2.

```bash
Rscript scripts/s5_pca_plot.R --counts counts.txt --metadata metadata.csv \
  [--color-by COL] [--shape-by COL] [--out pca.png] [--min-count 10] [--ntop 500] [--labels true]
```

- `--counts` takes `counts.txt` from step 5 directly, or a `.csv`/`.tsv` with gene IDs in column 1.
- `--color-by` defaults to the first metadata variable. `--ntop` sets how many of the most variable genes are used.
- Writes `pca.png` and `pca.csv` (PC coordinates per sample).

### 8–11. DGE and heatmap: `s6_dge_heatmap.R`

Runs DESeq2, filters hits by adjusted p-value and fold change, optionally maps gene IDs to symbols, and draws a heatmap of the top hits.

```bash
Rscript scripts/s6_dge_heatmap.R --counts counts.txt --metadata metadata.csv \
  --condition condition --treatment treated --reference untreated \
  [--covariates type] [--orgdb org.Dm.eg.db --key-type FLYBASE] \
  [--padj 0.05] [--lfc 0] [--top 50] [--heatmap-sig-only true] [--min-count 10] [--outdir dge_results]
```

- `--condition` is the metadata column to test. Fold changes are `--treatment` relative to `--reference`.
- `--covariates` (comma-separated) are adjusted for: the design becomes `~ covariates + condition`.
- `--orgdb` and `--key-type` add a `symbol` column. Use `--key-type ENSEMBL` (the default) for Ensembl IDs.
- Writes `all_results.csv`, `significant_results.csv`, `normalized_counts.csv`, and `deg_heatmap.png` (row z-scores of the top `--top` hits; skipped if fewer than 2 are significant) to `--outdir`.
- `--heatmap-sig-only false` plots the `--top` genes with the lowest adjusted p-value even when fewer than `--top` pass the cutoff. The heatmap title then says how many are significant. `significant_results.csv` is the same either way.
- Genes with no symbol in the org database keep their gene ID as the heatmap label.

Both R scripts print their full option list with `--help`. They load helpers from `scripts/dge_common.R`, which must sit in the same directory and is not run directly.

### Running the R steps on Explorer: `rstudio_rscript.sh`

The cluster's `R` module doesn't have DESeq2, while OnDemand RStudio runs R 4.5 from a container with the packages installed in your home library. This wrapper runs an R step as a SLURM job inside that same container:

```bash
sbatch scripts/rstudio_rscript.sh scripts/s6_dge_heatmap.R --counts counts.txt ...
```

The container sees only `$HOME`, `/tmp` and the working directory by default. The wrapper also mounts the folder above `scripts/`, which is this module. For inputs an:ywhere else, set `APPTAINER_BIND`, for example `APPTAINER_BIND=/scratch/$USER`.

Special thanks to Claude for helping me with dge_common.R (specifically when it came to the cli arguments) and also diagnosing the Rscript problem and writing rstudio_rscript.sh; I wrote the R scripts using my local IDE (IntelliJ IDEA with the R plugin) so it was pretty confusing when they did not work on the cluster.
