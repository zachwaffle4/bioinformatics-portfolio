# Broad Institute DGE Take-Home and Mock Interview

Differential gene expression workflow on a 7-sample *Drosophila* count matrix (`treated` vs. `untreated`, adjusted for sequencing layout `type`), paired with a mock technical interview and post-interview reflection.

## Samples

| Sample | Condition | Type | Lanes | Total reads | Exon counts | DESeq2 size factor |
|---|---|---|---:|---:|---:|---:|
| `treated1` | treated | single-read | 5 | 35,158,667 | 15,679,615 | 1.636 |
| `treated2` | treated | paired-end | 2 | 12,242,535 (x2) | 15,620,018 | 0.761 |
| `treated3` | treated | paired-end | 2 | 12,443,664 (x2) | 12,733,865 | 0.833 |
| `untreated1` | untreated | single-read | 2 | 17,812,866 | 14,924,838 | 1.138 |
| `untreated2` | untreated | single-read | 6 | 34,284,521 | 20,764,558 | 1.794 |
| `untreated3` | untreated | paired-end | 2 | 10,542,625 (x2) | 10,283,129 | 0.649 |
| `untreated4` | untreated | paired-end | 2 | 12,214,974 (x2) | 11,653,031 | 0.752 |

## Folder contents

| Path | What it is | Made by |
|---|---|---|
| [`BI_gene_counts.tsv`](BI_gene_counts.tsv) | Gene-by-sample raw counts (`FBgn*` IDs, 14,599 genes) | provided input |
| [`BI_sample_info.csv`](BI_sample_info.csv) | Sample metadata (`file`, `condition`, `type`, lanes, read/exon totals) | provided input |
| [`BI_Claude_prompt.docx`](BI_Claude_prompt.docx) | Technical interview prompt used for the mock screen | provided input |
| [`broad_dge_analysis.Rmd`](broad_dge_analysis.Rmd) | R Markdown DGE pipeline adapted from `module-4-dge/scripts/` | by hand |
| [`broad_dge_analysis.html`](broad_dge_analysis.html), [`broad_dge_analysis.pdf`](broad_dge_analysis.pdf) | Knitted report outputs | R Markdown |
| [`results/pca.png`](results/pca.png), [`results/pca.csv`](results/pca.csv) | Blind VST PCA (`design = ~ 1`, top 500 variable genes) | `broad_dge_analysis.Rmd` |
| [`results/all_results.csv`](results/all_results.csv) | DESeq2 results for all 9,921 tested genes, sorted by `padj` | `broad_dge_analysis.Rmd` |
| [`results/significant_results.csv`](results/significant_results.csv) | Significant genes (`padj < 0.05`, `log2FC >= 0`) | `broad_dge_analysis.Rmd` |
| [`results/normalized_counts.csv`](results/normalized_counts.csv) | DESeq2 size-factor-normalized counts | `broad_dge_analysis.Rmd` |
| [`results/deg_heatmap.png`](results/deg_heatmap.png) | Row Z-scores of normalized counts for the top 50 DEGs | `broad_dge_analysis.Rmd` |
| [`broad_interview_qna.md`](broad_interview_qna.md) | 10-question mock interview transcript and end-of-interview assessment | Gemini (from interview chat) |
| [`broad_interview_reflection.md`](broad_interview_reflection.md) | Post-interview reflection on gaps and next steps | by hand |

## Results

- **PCA** ([`results/pca.png`](results/pca.png)): Blind VST separates `treated` from `untreated` on PC1 (56% variance) and separates `single-read` (`treated1`, `untreated1`, `untreated2`) from `paired-end` samples on PC2 (30% variance).
- **DGE** (design `~ type + condition`, `treated` vs. `untreated`): 9,921 of 14,599 genes passed the `rowSums(counts) >= 10` pre-filter. At `padj < 0.05`, **1,086 genes are significant** (493 up and 593 down), with top hits including `sesB` (`FBgn0003360`), `SPARC` (`FBgn0026562`), `Kal1` (`FBgn0039155`), and `Ant2` (`FBgn0025111`).
- **Heatmap** ([`results/deg_heatmap.png`](results/deg_heatmap.png)): Clusters samples and the top 50 significant genes using row-wise Z-scores of `norm_counts` annotated by `condition` and `type`.

## How it was run

Knit [`broad_dge_analysis.Rmd`](broad_dge_analysis.Rmd) from inside `final-broad-interview/`:

```r
rmarkdown::render("broad_dge_analysis.Rmd")
```

Requires `DESeq2`, `ggplot2`, and `ComplexHeatmap`, plus `org.Dm.eg.db` and `AnnotationDbi` for FlyBase symbol mapping (`symbol` falls back to `NA` and `FBgn*` heatmap labels if `org.Dm.eg.db` is missing).

## Interview and reflection

- [`broad_interview_qna.md`](broad_interview_qna.md) records the 10-question mock screen and the post-interview critique of two strong areas, two gaps (`lfcShrink()` usage with `apeglm` vs. `ashr`, and `vst(..., blind = FALSE)` vs. batch removal plus linear-scale heatmap Z-scores), and one follow-up study area.
- [`broad_interview_reflection.md`](broad_interview_reflection.md) answers the reflection questions
