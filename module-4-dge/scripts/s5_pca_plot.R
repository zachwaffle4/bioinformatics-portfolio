#!/usr/bin/env Rscript
# Generate a PCA plot of samples from a counts table.

usage <- "
Usage:
  Rscript s5_pca_plot.R --counts COUNTS --metadata METADATA [options]

Required:
  --counts      Counts table: raw featureCounts output (counts.txt) or a .csv/.tsv
                with gene IDs in column 1 and one column per sample
  --metadata    Sample table (.csv or tab-separated). One row per sample; the sample
                column is named 'sample' (or is the first column). Other columns are
                sample variables, e.g. condition, cell, batch

Options:
  --color-by    Metadata column to color points by      (default: first variable)
  --shape-by    Metadata column to map to point shape   (default: none)
  --out         Output PNG                              (default: pca.png)
  --min-count   Drop genes with total count below this  (default: 10)
  --ntop        Use the N most variable genes           (default: 500)
  --labels      Label points with sample names          (default: true)

Outputs: the PNG plus <out>.csv with PC coordinates.
"

source(file.path((function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
})(), "dge_common.R"))

opts <- parse_args(
  defaults = list(counts = NA, metadata = NA, `color-by` = NA, `shape-by` = NA,
                  out = "pca.png", `min-count` = "10", ntop = "500", labels = "true"),
  required = c("counts", "metadata"),
  usage = usage
)

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

exp <- load_experiment(opts$counts, opts$metadata)
coldata <- exp$coldata
if (ncol(coldata) == 0) stop("Metadata needs at least one variable column besides the sample name")

color_by <- if (is.na(opts[["color-by"]])) colnames(coldata)[1] else opts[["color-by"]]
shape_by <- opts[["shape-by"]]
vars <- unique(c(color_by, if (!is.na(shape_by)) shape_by))
require_columns(coldata, vars)

# Design ~1: PCA should be blind to the experimental design
dds <- DESeqDataSetFromMatrix(countData = exp$counts, colData = coldata, design = ~ 1)
dds <- filter_low_counts(dds, as.numeric(opts[["min-count"]]))

# vst() needs >= 1000 genes; fall back to the slower transformation for small tables
vsd <- if (nrow(dds) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)

ntop <- min(as.integer(opts$ntop), nrow(dds))
pca <- plotPCA(vsd, intgroup = vars, ntop = ntop, returnData = TRUE)
pct <- round(100 * attr(pca, "percentVar"))

aes_map <- if (is.na(shape_by)) {
  aes(x = PC1, y = PC2, color = .data[[color_by]])
} else {
  aes(x = PC1, y = PC2, color = .data[[color_by]], shape = .data[[shape_by]])
}

p <- ggplot(pca, aes_map) +
  geom_point(size = 3.5) +
  xlab(paste0("PC1: ", pct[1], "% variance")) +
  ylab(paste0("PC2: ", pct[2], "% variance")) +
  labs(color = color_by, shape = if (!is.na(shape_by)) shape_by) +
  coord_fixed() +
  theme_bw()

if (as_flag(opts$labels)) {
  p <- p + geom_text(aes(label = name), vjust = -1, size = 3, show.legend = FALSE)
}

ggsave(opts$out, p, width = 7, height = 5, dpi = 150)
write.csv(pca, sub("\\.png$", ".csv", opts$out), row.names = FALSE)
message("Saved ", opts$out, " (PC1 ", pct[1], "%, PC2 ", pct[2], "%, top ", ntop, " genes)")
