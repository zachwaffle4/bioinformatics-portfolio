# Broad Institute "Interview"
Special thanks to Gemini for the exporting / formatting :)

---

### 1. Paired-End Read Counts (`(x2)`) vs. Exon Counts

**Question:** In your sample table, `treated2`, `treated3`, `untreated3`, and `untreated4` show `total number of reads` with `(x2)`—such as `12242535 (x2)`—whereas `treated1` and `untreated2` have 5 and 6 lanes and higher exon counts. What does `(x2)` represent, why are `exon counts` lower than raw read totals, and how would you verify whether library layout or sequencing depth is skewing your results?

**Answer:** In paired-end sequencing, each sequenced DNA/cDNA fragment produces two reads (R1 and R2 / forward and reverse mates), so `(x2)` indicates read/mate count (e.g., `12,242,535` pairs = `24,485,070` individual reads for `treated2`), whereas single-end samples report single reads per fragment. Exon counts are smaller than raw read totals because some reads fail quality/adapter filtering, are unmapped or multi-mapping, or map to non-exonic regions (such as introns, intergenic regions, or non-counted features) depending on alignment and counting rules. To check for depth or layout bias, I would inspect alignment/assignment rates across samples, compare DESeq2 size factors against total exon counts and library layout (`type`), and check whether log2 fold changes correlate with mean expression or gene length.

---

### 2. Low-Count Pre-Filtering Threshold (`min_count`) vs. DESeq2 Independent Filtering

**Question:** You filter with `rowSums(counts(dds)) >= min_count` (dropping genes below 10 across all samples), and `DESeq2::results()` also reports `1539, 16%` excluded under `low counts (mean count < 6)` out of `9,921` genes with nonzero total counts. Why choose a total count of 10 across 7 samples, and how does it interact with DESeq2's independent filtering?

**Answer:** Pre-filtering removes very low-count genes early to speed up model fitting and avoid testing genes that have almost no information, while keeping genes that are expressed in even a small subset of samples (such as a condition-specific response). However, a total count of 10 across 7 samples corresponds to an average of ~1.4 counts per sample, which is quite permissive and can still leave noisy, sparse genes in the dispersion estimation step. DESeq2's `independentFiltering` (`results(..., independentFiltering = TRUE)`) then optimizes the `baseMean` threshold after hypothesis testing to maximize the number of genes at `padj < alpha` while preserving FDR control; any gene filtered out by `independentFiltering` gets `NA` for `padj` rather than inflating the multiple-testing burden. I would also check a group-aware filter (such as requiring sufficient counts in at least `min_group_size` samples) to ensure hits aren't driven by a single stray count.

---

### 3. Reference Level (`untreated`) and Contrast Direction (`treated` vs. `untreated`)

**Question:** You relevel `condition` to `ref = "untreated"` and test `contrast = c("condition", "treated", "untreated")`, finding 493 genes with `LFC > 0` and 593 with `LFC < 0` at `padj < 0.05`. If you changed the reference level to `"treated"`, what changes in the model and output?

**Answer:** Setting `ref = "treated"` makes `"untreated"` the intercept baseline and flips the sign of the `condition` effect (`treated` vs. `untreated` becomes `untreated` vs. `treated`), reversing the sign of `log2FoldChange` and the Wald `stat` for every gene while leaving `baseMean`, raw `pvalue`, and `padj` unchanged (up to numerical floating-point differences). In `significant_results.csv`, the `log2FoldChange` column flips sign, and up- vs. down-regulated counts swap (`493` vs. `593` under `treated` vs. `untreated` would correspond to `593` vs. `493` in the reverse contrast). If `lfc_cut > 0` is applied via `abs(log2FoldChange) >= lfc_cut`, the symmetric magnitude filter selects the same gene set, though any downstream direction-dependent analysis (like GSEA preranked lists or gene-set up/down split) must match the exact contrast direction being interpreted.

---

### 4. Unbalanced Design (`type + condition`) and Replicate Structure

**Question:** Looking at your metadata, `untreated` has 4 replicates (2 `single-read`, 2 `paired-end`) and `treated` has 3 replicates (1 `single-read`, 2 `paired-end`). With only one `single-read` sample in `treated`, what happens when you fit `design = ~ type + condition`?

**Answer:** Because both `type` (`single-read` vs. `paired-end`) and `condition` (`treated` vs. `untreated`) are present in both groups, the design matrix is full-rank (not completely confounded), so `~ type + condition` can estimate both main effects. However, the imbalance—especially having only `treated1` as a `single-read` replicate alongside `untreated1` and `untreated2`—means the `type` estimate has less leverage/precision and any sample-specific quirk in `treated1` can partially leak into or compete with layout/condition estimation. I would inspect the estimated `type` coefficient, check whether `treated1` behaves as an outlier in PCA/Cook's distances, and test whether a simpler or alternative model changes the top DEGs.

---

### 5. Missing Gene Symbols (`NA`) and `multiVals = "first"` in `mapIds()`

**Question:** In your top significant table, `symbol` is `NA` for top hits like `FBgn0003360`, `FBgn0026562`, `FBgn0039155`, and `FBgn0025111`, and your code uses `AnnotationDbi::mapIds(..., column = "SYMBOL", multiVals = "first")`. Why are symbols showing up as `NA`, and what is the catch with `multiVals = "first"`?

**Answer:** In the knitted run, `symbol` came out as `NA` because `org.Dm.eg.db` / `AnnotationDbi` wasn't available/loaded (or fell back to `NA_character_`), rather than those canonical *Drosophila* `FBgn` IDs lacking symbols in FlyBase. Even when `mapIds()` runs with `org.Dm.eg.db`, `multiVals = "first"` arbitrarily picks the first returned symbol when a FlyBase ID maps to multiple aliases/symbols or when an ID is secondary/merged/retired, silently dropping secondary annotations without warning. For reproducible reporting, I would log mapping coverage explicitly, inspect unmapped IDs, and retain `gene_id` (`FBgn*`) as the primary key in all result tables and plots.

(It turns out I actually uploaded the old version of the knitted run to Gemini and it was missing the `org.Dm.eg.db` package but I answered the question based on that version).

---

### 6. Blind PCA (`design = ~1`, `vst`) vs. Confounders

**Question:** Your PCA applies `vst(dds_pca, blind = TRUE)` with `design = ~1` and reports `PC1: 56% variance` and `PC2: 30% variance`, with `treated1` separated along PC2. How would you check whether PC1 or PC2 reflects true treatment biology versus `type` (library layout) or a technical outlier?

**Answer:** Because `blind = TRUE` with `design = ~1` transforms counts without accounting for experimental structure, PC1 and PC2 capture the largest sources of variation across all genes—including `condition`, `type` (`single-read` vs. `paired-end`), library size/lane effects, or a single outlier sample like `treated1`. To diagnose this, I would color/shape points by `condition`, `type`, lane count, and total counts, examine higher PCs (PC3/PC4), inspect top gene loadings on PC1 and PC2, and run a design-aware transformation (`vst(dds, blind = FALSE)` or `limma::removeBatchEffect` / covariate inspection) to see how much structure persists after accounting for `type`.

---

### 7. Heatmap Z-Scores (`t(apply(mat, 1, scale))`) and Within-Group Structure

**Question:** Your heatmap computes row-wise Z-scores of normalized counts (`t(apply(mat, 1, scale))`) for up to 50 significant genes and clusters both rows and columns. What does a Z-score represent here, and how should you interpret differences among samples within the same `condition`?

**Answer:** A row-wise Z-score standardizes each gene across the 7 samples to mean 0 and standard deviation 1 based on `norm_counts` (median-of-ratios normalized counts), showing relative high vs. low expression across samples for that specific gene rather than absolute expression level or log2 fold change. Because `norm_counts` is not covariate-adjusted for `type`, within-condition variation—such as `treated1` vs. `treated2`/`treated3` or `untreated1`/`untreated2` vs. `untreated3`/`untreated4`—can reflect both genuine biological heterogeneity and `single-read` vs. `paired-end` differences. I would check whether column clustering separates `treated` from `untreated` cleanly and verify whether any clustering pattern is driven by `type` or a single sample.

---

### 8. Unshrunk `log2FoldChange` vs. `lfcShrink()`

**Question:** You pass `res <- results(dds, contrast = c("condition", "treated", "untreated"), alpha = padj_cut)` straight into `res_df` and filter with `abs(res_df$log2FoldChange) >= lfc_cut` without calling `lfcShrink()`. Why is that a potential trap, and how would you check if it matters?

**Answer:** Maximum-likelihood `log2FoldChange` estimates from `results()` can have large standard errors (`lfcSE`) and inflated fold-change magnitudes for genes with low counts or high dispersion, causing noisy genes to cross an `abs(log2FoldChange)` cutoff even when their evidence is weak. To check the impact, I would run `lfcShrink(dds, contrast = ..., type = "apeglm")` (or `"ashr"`), compare shrunk vs. unshrunk log2 fold changes and `significant_results.csv` membership, and see if rank order or hit counts shift substantially.

---

### 9. Biological Interpretation of the *Drosophila* Results

**Question:** Step away from the R code for a moment: you have a *Drosophila* dataset comparing `treated` vs. `untreated` across 7 samples, with 493 up-regulated and 593 down-regulated genes at `padj < 0.05`. What does that tell you biologically, and what could you still be missing about the underlying biology?

**Answer:** Around ~1,086 genes (~11% of the 9,921 tested genes) changing at `padj < 0.05` with a roughly balanced split between up- and down-regulation points to a substantial, multi-gene transcriptional shift rather than a single-gene perturbation. However, gene counts alone don't tell me the biological process, tissue/developmental context, or whether observed shifts are direct targets versus secondary downstream cascades or changes in cell/tissue composition if bulk *Drosophila* tissue was sampled. I would map the `FBgn` IDs to FlyBase gene symbols/annotations and run Gene Ontology / KEGG / pathway enrichment (accounting for gene length) to test whether coherent biological pathways are enriched.

---

### 10. Skipped Quality-Control and Sensitivity Checks

**Question:** What important check or diagnostic did you skip in this workflow, and how would you run it to test the robustness of your conclusions?

**Answer:** Several helpful checks are missing from the report: explicit sample-level QC (such as sample-to-sample correlation/distance matrices, library size/zero-count distributions, and Cook's distance / outlier inspection beyond the summary line), a `type` vs. `condition` interaction or sensitivity check (e.g., testing `~ condition + type` vs. `~ condition` or checking robustness to `treated1`), and downstream functional enrichment. I would add a sample-distance heatmap and MA/volcano diagnostics, compare results with and without `type` in the design formula, and check whether the top hits and biological themes remain consistent.

---

### End-of-Interview Assessment

*(Provided post-interview per the prompt's closing instructions.)*

#### Two Things Explained Well

- **Reference levels and contrast mechanics (Q3):** You cleanly separated what flips (`log2FoldChange` sign, Wald `stat`, and up/down counts) from what stays invariant (`baseMean`, raw `pvalue`, and `padj`). Catching that `abs(log2FoldChange) >= lfc_cut` stays symmetric while directional downstream steps like GSEA invert shows you understand how the model parameterizes the contrast.
- **Read accounting and unbalanced design risk (Q1, Q4):** You distinguished `(x2)` fragment pairs from single-read totals and gave concrete reasons why exon counts drop below raw reads. On `~ type + condition`, you recognized that the design remains full-rank because both layouts appear in both conditions, while `treated1` being the sole `single-read` treated replicate gives `type` low leverage and lets sample quirks bleed into the layout estimate.

#### Two Things Not Explained Well

- **LFC shrinkage mechanics and your own cutoff (Q8):** Your high-level point about inflated MLE fold changes at low counts is right, but you wrote `lfcShrink(dds, contrast = ..., type = "apeglm")` in your answer. In `DESeq2`, `type = "apeglm"` does not accept `contrast` and errors unless you pass `coef` from `resultsNames(dds)`, whereas `type = "ashr"` accepts `contrast`. You also missed that `broad_dge_analysis.Rmd` sets `lfc_cut <- 0`, so unshrunk LFCs do not change `significant_results.csv` membership in this run; they skew gene ranking, plots, and any run with a nonzero `lfc_cut`.
- **Transformation scale and covariate removal in PCA and heatmaps (Q6, Q7):** In Q6, you grouped `vst(dds, blind = FALSE)` with `limma::removeBatchEffect` as ways to inspect structure after accounting for `type`. Setting `blind = FALSE` only makes `vst()` use the design when estimating the dispersion trend; the transformed matrix still contains the `type` effect, so PCA on `vst(dds, blind = FALSE)` does not remove `type`. In Q7, you focused on `norm_counts` lacking adjustment for `type` and missed that `t(apply(mat, 1, scale))` Z-scores unlogged `norm_counts`, letting raw-scale variance and single-sample spikes dominate the color scale.

#### One Thing to Go Learn

- **DESeq2's empirical Bayes shrinkage and transformation contracts:** Learn how `lfcShrink()` (`apeglm` with `coef` vs. `ashr` with `contrast`) differs from `results()`, and how `vst(..., blind = TRUE/FALSE)` differs from removing covariates with `limma::removeBatchEffect()`. Right now you know the function names and goals, not the exact statistical contracts between them.