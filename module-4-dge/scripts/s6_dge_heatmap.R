#!/usr/bin/env Rscript
# Differential expression with DESeq2, then a heatmap of the top hits.

usage <- "
Usage:
  Rscript s6_dge_heatmap.R --counts COUNTS --metadata METADATA \\
      --condition COLUMN --treatment LEVEL --reference LEVEL [options]

Required:
  --counts       Counts table: raw featureCounts output (counts.txt) or a .csv/.tsv
                 with gene IDs in column 1 and one column per sample
  --metadata     Sample table (.csv or tab-separated). One row per sample; the sample
                 column is named 'sample' (or is the first column)
  --condition    Metadata column holding the variable of interest
  --treatment    Level of --condition that is the numerator of the fold change
  --reference    Level of --condition used as the baseline

Options:
  --covariates   Comma-separated metadata columns to adjust for, e.g. cell,batch
                 (design becomes ~ covariates + condition)
  --orgdb        AnnotationDbi org package for gene symbols, e.g. org.Dm.eg.db
                 or org.Hs.eg.db (default: no symbol mapping, gene IDs are shown)
  --key-type     ID type of the counts table row names, e.g. ENSEMBL, FLYBASE
                 (default: ENSEMBL)
  --padj         Adjusted p-value cutoff                 (default: 0.05)
  --lfc          Minimum |log2 fold change| for hits     (default: 0)
  --top          Number of hits shown in the heatmap     (default: 50)
  --heatmap-sig-only
                 true: heatmap shows only significant hits (may be fewer than
                 --top). false: heatmap shows the --top genes with the lowest
                 padj even if some miss the cutoff; the title says how many
                 pass it. significant_results.csv is unaffected (default: true)
  --min-count   Drop genes with total count below this  (default: 10)
  --outdir       Output directory                        (default: dge_results)

Outputs (in --outdir): all_results.csv, significant_results.csv, deg_heatmap.png,
and normalized_counts.csv.
"

source(file.path((function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "dge_common.R"))

opts <- parse_args(
  defaults = list(counts = NA, metadata = NA, condition = NA, treatment = NA,
                  reference = NA, covariates = NA, orgdb = NA, `key-type` = "ENSEMBL",
                  padj = "0.05", lfc = "0", top = "50", `heatmap-sig-only` = "true",
                  `min-count` = "10", outdir = "dge_results"),
  required = c("counts", "metadata", "condition", "treatment", "reference"),
  usage = usage
)

suppressPackageStartupMessages({
  library(DESeq2)
  library(ComplexHeatmap)
})

cond <- opts$condition
covars <- split_list(opts$covariates)
padj_cut <- as.numeric(opts$padj)
lfc_cut <- as.numeric(opts$lfc)
top_n <- as.integer(opts$top)

exp <- load_experiment(opts$counts, opts$metadata)
coldata <- exp$coldata
require_columns(coldata, c(cond, covars))

levels_found <- unique(as.character(coldata[[cond]]))
for (lv in c(opts$treatment, opts$reference)) {
  if (!lv %in% levels_found) {
    stop("Level '", lv, "' not found in column '", cond, "'. Found: ",
         paste(levels_found, collapse = ", "))
  }
}
if (opts$treatment == opts$reference) stop("--treatment and --reference must differ")

# Make the reference level explicit so fold changes read treatment vs reference
coldata[[cond]] <- relevel(factor(coldata[[cond]]), ref = opts$reference)
for (cv in covars) coldata[[cv]] <- factor(coldata[[cv]])

design <- reformulate(c(covars, cond))
message("Design: ", deparse(design))

dds <- DESeqDataSetFromMatrix(countData = exp$counts, colData = coldata, design = design)
dds <- filter_low_counts(dds, as.numeric(opts[["min-count"]]))
dds <- DESeq(dds)

res <- results(dds, contrast = c(cond, opts$treatment, opts$reference), alpha = padj_cut)
message("Contrast: ", opts$treatment, " vs ", opts$reference)
summary(res)

# Gene symbols (optional)
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df$symbol <- NA_character_
if (!is.na(opts$orgdb)) {
  suppressPackageStartupMessages(library(opts$orgdb, character.only = TRUE))
  db <- get(opts$orgdb)
  res_df$symbol <- unname(AnnotationDbi::mapIds(
    db, keys = res_df$gene_id, keytype = opts[["key-type"]],
    column = "SYMBOL", multiVals = "first"
  ))
  message("Mapped symbols for ", sum(!is.na(res_df$symbol)), " of ", nrow(res_df), " genes")
}
res_df <- res_df[, c("gene_id", "symbol", setdiff(colnames(res_df), c("gene_id", "symbol")))]

dir.create(opts$outdir, showWarnings = FALSE, recursive = TRUE)
write.csv(res_df[order(res_df$padj), ], file.path(opts$outdir, "all_results.csv"), row.names = FALSE)

# Significant hits, ranked by adjusted p-value
is_sig <- !is.na(res_df$padj) & res_df$padj < padj_cut & abs(res_df$log2FoldChange) >= lfc_cut
sigs <- res_df[is_sig, ]
sigs <- sigs[order(sigs$padj), ]
write.csv(sigs, file.path(opts$outdir, "significant_results.csv"), row.names = FALSE)
message(nrow(sigs), " significant genes (padj < ", padj_cut, ", |log2FC| >= ", lfc_cut, ")")

norm_counts <- counts(dds, normalized = TRUE)
write.csv(norm_counts, file.path(opts$outdir, "normalized_counts.csv"))

# Genes eligible for the heatmap: significant hits only, or every tested gene
# ranked by adjusted p-value when --heatmap-sig-only is false
sig_only <- as_flag(opts[["heatmap-sig-only"]])
pool <- if (sig_only) sigs else {
  tested <- res_df[!is.na(res_df$padj), ]
  tested[order(tested$padj), ]
}

if (nrow(pool) < 2) {
  message("Fewer than 2 genes to plot; skipping heatmap.")
  quit(status = 0)
}

# Heatmap of the top genes (row-wise z-scores of normalized counts)
top <- head(pool, top_n)
mat <- norm_counts[top$gene_id, , drop = FALSE]
mat <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]   # constant rows cannot be z-scored
mat_z <- t(apply(mat, 1, scale))
colnames(mat_z) <- colnames(mat)

labels <- top$symbol[match(rownames(mat_z), top$gene_id)]
labels <- ifelse(is.na(labels), rownames(mat_z), labels)

ann <- HeatmapAnnotation(df = as.data.frame(coldata[, c(cond, covars), drop = FALSE]))

hmap <- Heatmap(
  mat_z,
  name = "Z-score",
  top_annotation = ann,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  row_labels = labels,
  row_names_gp = grid::gpar(fontsize = 8),
  column_title = if (sig_only) {
    paste0("Top ", nrow(mat_z), " DEGs: ", opts$treatment, " vs ", opts$reference)
  } else {
    paste0("Top ", nrow(mat_z), " genes by padj: ", opts$treatment, " vs ", opts$reference,
           "\n(", sum(rownames(mat_z) %in% sigs$gene_id), " with padj < ", padj_cut, ")")
  }
)

png(file.path(opts$outdir, "deg_heatmap.png"),
    width = max(800, 80 * ncol(mat_z) + 400), height = max(600, 25 * nrow(mat_z) + 300), res = 150)
draw(hmap)
invisible(dev.off())
message("Results written to ", opts$outdir)
