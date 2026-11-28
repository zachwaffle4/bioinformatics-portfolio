# Module 4: Differential Gene Expression

RNA-seq workflow from raw reads to differentially expressed genes. The scripts in `scripts/` are generic SLURM jobs: they take paths as arguments, so they work on any dataset.

## Progress

- [x] 1. Accessing the required data, in this case from the GEO database
- [x] 2. Assessing the quality of the fastq files
- [x] 3. Indexing the genome
- [x] 4. Aligning the reads
- [x] 5. Generating a counts table
- [ ] 6. Generating a metadata table, and DESeq2 object
- [ ] 7. Generating a PCA plot
- [ ] 8. Performing DGE analysis on the DESeq2 object
- [ ] 9. Adjusting the p-value to narrow down the hits
- [ ] 10. Assigning gene symbols to Ensembl gene IDs
- [ ] 11. Generating a heatmap and saving it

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

Paired-end or single-end is detected per sample from whether `<run>_2.fastq` exists. Set `CONDA_ENV` or `STAR_RAM` to override the environment or the BAM-sorting memory.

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

Pass the same GTF used to build the index in step 3. Example with overrides: `PAIRED=0 sbatch scripts/s4_create_counts.sh annotation.gtf`.

`counts.txt` is large and gitignored.
