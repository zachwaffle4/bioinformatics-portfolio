# Dexamethasone vs untreated

Differential expression after treating airway smooth muscle cells with dexamethasone! Data are from GEO series [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) (Himes et al. 2014, *PLoS ONE*).

The pipeline is the generic one in [`../scripts/`](../scripts), documented in the [module README](../README.md).

## Samples

| Sample | Cell line | Treatment | SRA run | Pairs aligned | Uniquely mapped | Pairs assigned to genes |
|---|---|---|---|---:|---:|---:|
| N61311_untreated | N61311 | untreated | SRR1039508 | 22,935,521 | 93.3% | 18,819,744 |
| N61311_dex | N61311 | dex | SRR1039509 | 21,155,707 | 92.4% | 17,259,271 |
| N052611_untreated | N052611 | untreated | SRR1039512 | 28,136,282 | 94.5% | 23,496,542 |
| N052611_dex | N052611 | dex | SRR1039513 | 16,823,088 | 94.3% | 14,146,305 |
| N080611_untreated | N080611 | untreated | SRR1039516 | 27,298,970 | 94.0% | 22,539,054 |
| N080611_dex | N080611 | dex | SRR1039517 | 34,298,260 | 94.7% | 28,731,817 |
| N061011_untreated | N061011 | untreated | SRR1039520 | 21,275,888 | 94.3% | 17,695,244 |
| N061011_dex | N061011 | dex | SRR1039521 | 23,487,860 | 94.1% | 19,716,222 |

Sample names and treatments come from the GEO sample titles.

## Folder contents

| Path | What it is | Made by |
|---|---|---|
| `input/accessions.txt` | SRA run accessions | by hand, from GEO |
| `input/samples.tsv` | sample sheet: sample name → run | by hand |
| `input/metadata.csv` | sample table for DESeq2: `sample, cell, treatment, run` | by hand |
| `qc/multiqc_report.html`, `qc/multiqc_report_data/` | FastQC, STAR and featureCounts summary for these 8 samples | FastQC (`s2`) + MultiQC |
| `qc/star_logs/*_Log.final.out` | STAR alignment statistics per sample | `s3_star_align.sh` |
| `qc/counts.txt.summary` | featureCounts assignment summary | `s4_create_counts.sh` |
| `counts/counts.txt.gz` | gene × sample read-pair counts (featureCounts format, gzipped) | `s4_create_counts.sh` |
| `results/pca.png`, `results/pca.csv` | PCA of the 500 most variable genes (VST, blind) | `s5_pca_plot.R` |
| `results/all_results.csv` | DESeq2 results for every tested gene, sorted by padj | `s6_dge_heatmap.R` |
| `results/significant_results.csv` | genes with padj < 0.05 | `s6_dge_heatmap.R` |
| `results/normalized_counts.csv` | DESeq2 size-factor-normalized counts | `s6_dge_heatmap.R` |
| `results/deg_heatmap.png` | top 50 significant genes, row z-scores, gene symbols | `s6_dge_heatmap.R` |

## Results

- **PCA** ([`results/pca.png`](results/pca.png)): PC1 (42% of variance) separates dexamethasone from untreated samples in all four cell lines. PC2 (26%) mostly reflects cell line.
- **DGE** (design `~ cell + treatment`, so each treated sample is compared within its own cell line): **4,065 genes at padj < 0.05**, 2,257 up and 1,808 down. 23,615 genes passed the count filter (total ≥ 10).
- **Heatmap** ([`results/deg_heatmap.png`](results/deg_heatmap.png)): all 50 rows are labeled with gene symbols, and the samples cluster by treatment.

## How it was run

Download, QC, alignment and counting ran once for all 12 untreated, dexamethasone and albuterol runs in `/scratch/harel.z/airway`. This folder holds the 8-sample subset for this comparison. Steps in order, each waiting for the previous one (`sbatch -d afterok:<jobid>`):

```bash
S=/courses/BIOL2406.202710/students/harel.z/bioinformatics-portfolio/module-4-dge/scripts
sbatch $S/s1_prefetch_dump.sh accessions.txt sra_files fastq_files
sbatch $S/s1b_check_fastq.sh expected_spots.tsv fastq_files
sbatch -c 8 -t 08:00:00 $S/s2_quality_report.sh fastq_files fastqc_reports multiqc_report
sbatch --mem=80G $S/s3_star_align.sh samples.tsv GenomeDir fastq_files aligned_output
sbatch $S/s4_create_counts.sh Homo_sapiens.GRCh38.115.gtf aligned_output counts.txt
```

The counts table and featureCounts summary were then split to this folder's 8 samples, and MultiQC was rerun on their FastQC, STAR and featureCounts output. The R steps ran from this folder using only the files in it:

```bash
cd module-4-dge/dexamethasone
sbatch ../scripts/rstudio_rscript.sh ../scripts/s5_pca_plot.R \
  --counts counts/counts.txt.gz --metadata input/metadata.csv \
  --color-by treatment --shape-by cell --out results/pca.png
sbatch ../scripts/rstudio_rscript.sh ../scripts/s6_dge_heatmap.R \
  --counts counts/counts.txt.gz --metadata input/metadata.csv \
  --condition treatment --treatment dex --reference untreated --covariates cell \
  --orgdb org.Hs.eg.db --key-type ENSEMBL --top 50 --outdir results
```

## Large input files (not in the repo)

| File | Size | Location | To regenerate |
|---|---|---|---|
| SRA downloads (`*.sra`) | 26 GB | `/scratch/harel.z/airway/sra_files/` | `s1` with `input/accessions.txt` |
| FASTQs | 160 GB | `/scratch/harel.z/airway/fastq_files/` | `s1` |
| BAMs | 31 GB | `/scratch/harel.z/airway/aligned_output/` | `s3` |
| Genome FASTA (Ensembl GRCh38 primary assembly) | 3.1 GB | `/courses/BIOL2406.202710/students/harel.z/inclass/genomes/ref/H_sapiens_primary_assembly.fa` | Ensembl FTP |
| STAR index | 29 GB | `/courses/BIOL2406.202710/students/harel.z/inclass/genomes/rnaseq/star_genome_dir/` | step 3 command in the module README |
| Annotation (Ensembl 115 GTF) | 3.1 GB | `/scratch/harel.z/airway/Homo_sapiens.GRCh38.115.gtf` | `ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/` |
