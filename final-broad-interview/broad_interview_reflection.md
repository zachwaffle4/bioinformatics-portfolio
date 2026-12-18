# Broad Institute "Interview" Reflection

---

### Which question was hardest, and why? Not which one you answered worst, but which one exposed something you had not thought about.

Question 8 on unshrunk `log2FoldChange` vs. `lfcShrink()` was the hardest. When I wrote `broad_dge_analysis.Rmd`, I pulled `results()` straight into `significant_results.csv` without thinking about how noisy low-count or high-dispersion genes get inflated fold-change estimates. Even while answering, I missed two concrete details from my own code: `lfc_cut` was set to `0` so gene membership would not actually change in this run, only rankings and plots, and `lfcShrink()` with `type = "apeglm"` expects `coef` rather than `contrast`.

### Was there a point where you realized your answer was wrong while giving it? Describe what happened.

Yes, twice while typing. On Question 5, I got tripped up trying to explain why top FlyBase IDs had `NA` in the `symbol` column. While working through it, I realized I had uploaded an older knitted version of the report that did not have `org.Dm.eg.db` installed, so I finished the answer for the version the interviewer had and added a note about it in `broad_interview_qna.md`. On Question 7, I also had to course-correct mid-answer on the heatmap Z-scores and what drove differences within `condition`, because `norm_counts` was neither adjusted for `type` nor log-transformed before scaling.

### The interviewer named one thing to go learn. Do you agree? If yes, how would you go about learning it. If no, say why not.

Yes, I agree. The one thing to go learn is how DESeq2's shrinkage and variance-stabilizing transformations work under the hood, especially `lfcShrink()` and the difference between `vst(..., blind = FALSE)` and removing a covariate with `limma::removeBatchEffect()`. I treated `lfcShrink()` as an optional add-on and conflated `blind = FALSE` with batch removal. To learn this properly, I will read the `DESeq2` vignette sections on LFC shrinkage and count transformations, inspect `resultsNames(dds)`, run `lfcShrink()` with both `apeglm` using `coef` and `ashr` using `contrast` on this dataset to compare MA plots and rankings, and compare PCA plots before and after `limma::removeBatchEffect()`.

### What would you do differently if you redid the analysis now?

First, I would add `lfcShrink()` using `coef = "condition_treated_vs_untreated"` with `apeglm`, or `ashr` with `contrast`, and inspect MA plots before choosing an `lfc_cut`. Second, I would switch the heatmap input from linear `norm_counts` to `vst` counts so raw-scale variance does not skew the Z-scores, and check a `type`-adjusted version alongside it. Third, I would replace `rowSums(counts(dds)) >= 10` with a group-aware filter requiring minimum counts in at least `min_group_size` samples before dispersion estimation. Fourth, I would verify `org.Dm.eg.db` is loaded in the final knit, log mapping coverage and `multiVals = "first"` collisions, and run GO or KEGG enrichment on the DEGs. Finally, I would add sample-distance heatmaps, check Cook's distances and `treated1` leverage explicitly, and run a sensitivity check comparing `~ type + condition` against `~ condition`.