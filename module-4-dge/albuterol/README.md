# Albuterol vs untreated

The pipeline is the generic one in [`../scripts/`](../scripts), documented in the [module README](../README.md).

## Samples

| Sample | Cell line | Treatment | SRA run | Pairs aligned | Uniquely mapped | Pairs assigned to genes |
|---|---|---|---|---:|---:|---:|
| N61311_untreated | N61311 | untreated | SRR1039508 | 22,935,521 | 93.3% | 18,819,744 |
| N61311_alb | N61311 | alb | SRR1039510 | 22,852,619 | 92.8% | 18,637,863 |
| N052611_untreated | N052611 | untreated | SRR1039512 | 28,136,282 | 94.5% | 23,496,542 |
| N052611_alb | N052611 | alb | SRR1039514 | 40,021,727 | 93.9% | 33,436,742 |
| N080611_untreated | N080611 | untreated | SRR1039516 | 27,298,970 | 94.0% | 22,539,054 |
| N080611_alb | N080611 | alb | SRR1039518 | 30,441,200 | 94.1% | 25,349,894 |
| N061011_untreated | N061011 | untreated | SRR1039520 | 21,275,888 | 94.3% | 17,695,244 |
| N061011_alb | N061011 | alb | SRR1039522 | 28,133,499 | 94.1% | 23,375,019 |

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
| `results/deg_heatmap.png` | top 50 genes by padj, row z-scores, gene symbols | `s6_dge_heatmap.R` |

## Results

- **PCA** ([`results/pca.png`](results/pca.png)): PC1 (48% of variance) mostly separates cell lines, not treatment. N61311 and N061011 albuterol samples sit almost on top of their untreated controls, while N052611 and N080611 shift further.
- **DGE** (design `~ cell + treatment`, so each treated sample is compared within its own cell line): **17 genes at padj < 0.05**, 7 up and 10 down. 24,279 genes passed the count filter (total ≥ 10). Albuterol's effect on expression in these cells is much weaker than dexamethasone's (4,065 genes).
- **Heatmap** ([`results/deg_heatmap.png`](results/deg_heatmap.png)): only 17 genes pass the cutoff, so to show the required top 50 the heatmap uses the 50 genes with the lowest adjusted p-value (`--heatmap-sig-only false`).
- **One unlabeled row:** `ENSG00000261468` is an unnamed lncRNA on chromosome 3. Neither org.Hs.eg.db nor the Ensembl 115 GTF gives it a symbol, so it is labeled with its Ensembl ID.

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
cd module-4-dge/albuterol
sbatch ../scripts/rstudio_rscript.sh ../scripts/s5_pca_plot.R \
  --counts counts/counts.txt.gz --metadata input/metadata.csv \
  --color-by treatment --shape-by cell --out results/pca.png
sbatch ../scripts/rstudio_rscript.sh ../scripts/s6_dge_heatmap.R \
  --counts counts/counts.txt.gz --metadata input/metadata.csv \
  --condition treatment --treatment alb --reference untreated --covariates cell \
  --orgdb org.Hs.eg.db --key-type ENSEMBL --top 50 --heatmap-sig-only false --outdir results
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

`/scratch/harel.z` is readable only by its owner. The `/courses` paths are readable by course staff.
