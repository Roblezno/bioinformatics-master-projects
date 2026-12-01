#!/usr/bin/env Rscript
# Differential expression ObP1 vs ObN1 with DESeq2, one analysis per RNA
# preparation (total RNA, rRNA-depleted, RNaseR), as in Zheludev et al. (2024).
#
# 1. Count matrix from featureCounts (step 05):
#      - the 12 rRNA genes are removed;
#      - the obelisk sense and antisense rows are added up into one row,
#        Obelisk_000003 (the paper also grouped both strands).
# 2. For each preparation, the 6 ObP1 and ObN1 runs (the media controls have
#    almost no reads and are left out): design ~ strain with ObN1 as the
#    reference, Wald test, significant = adjusted p-value (Benjamini-Hochberg)
#    < 0.05, no log2 fold change threshold (the paper used q < 0.05).
#    No pre-filtering: DESeq2 already sets padj = NA for the genes with too
#    few counts (independent filtering).
# 3. Figures:
#      - PCA, one panel per preparation: variance-stabilised counts, 500 most
#        variable genes. The obelisk is left out, otherwise it makes PC1 by
#        itself; the PCA shows whether the host genes alone separate ObP1 from
#        ObN1. Each point is labelled with its replicate (A, B, C).
#      - Volcano plot: log2 fold change against -log10(padj), one panel per
#        preparation, DE genes in red and the obelisk labelled.
#
# Outputs:
#   results/de/<prep>.tsv       all genes, sorted by adjusted p-value
#   results/de/summary.tsv      per preparation: tested genes, DE genes, obelisk row
#   results/de/pca.png          PCA, one panel per preparation
#   results/de/volcano.png      volcano plot, one panel per preparation
#
# Usage (called by scripts/06_de.sh):
#   Rscript scripts/deseq2.R

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

COUNTS <- "results/counts/featureCounts.txt"
SAMPLES <- "config/samples_A.tsv"
GENES <- "data/ref/genes.tsv"
OUTDIR <- "results/de"
OBELISK <- "Obelisk_000003"
PREPS <- c("totalRNA", "rRNAdep", "RNaseR")
ALPHA <- 0.05

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
samples <- read.delim(SAMPLES)
rownames(samples) <- samples$run
genes <- read.delim(GENES)

# --- 1. Count matrix -------------------------------------------------------------
fc <- read.delim(COUNTS, comment.char = "#", check.names = FALSE)
counts <- as.matrix(fc[, 7:ncol(fc)])
rownames(counts) <- fc$Geneid
colnames(counts) <- sub("data/bam/(.*)\\.bam", "\\1", colnames(counts))

rrna <- genes$gene_id[genes$biotype == "rRNA"]
counts <- counts[!rownames(counts) %in% rrna, ]

antisense <- paste0(OBELISK, "_antisense")
counts[OBELISK, ] <- counts[OBELISK, ] + counts[antisense, ]
counts <- counts[rownames(counts) != antisense, ]
cat("Genes in the count matrix:", nrow(counts), "\n")

# --- 2. DESeq2 per preparation ---------------------------------------------------
summary_rows <- list()
all_tables <- list()
pca_tables <- list()
for (prep in PREPS) {
  cat("\n=== DESeq2:", prep, "===\n")
  info <- samples[samples$prep == prep & samples$strain %in% c("ObP1", "ObN1"), ]
  info$strain <- factor(info$strain, levels = c("ObN1", "ObP1"))

  dds <- DESeqDataSetFromMatrix(counts[, info$run], colData = info, design = ~strain)
  dds <- DESeq(dds)
  cat("Size factors:\n")
  print(data.frame(sample = info$sample, size_factor = round(sizeFactors(dds), 3)))

  # PCA of the host genes. varianceStabilizingTransformation() instead of
  # vst(): vst() needs 1000 genes with a mean count > 5, which total RNA may
  # not have.
  # The % of variance of each PC goes into the panel title.
  vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
  pca <- plotPCA(vsd[rownames(vsd) != OBELISK, ], intgroup = "strain", returnData = TRUE)
  variance <- round(100 * attr(pca, "percentVar"))
  pca$prep <- paste0(prep, " (PC1 ", variance[1], "%, PC2 ", variance[2], "%)")
  pca$replicate <- info$replicate
  pca_tables[[prep]] <- pca

  res <- results(dds, contrast = c("strain", "ObP1", "ObN1"), alpha = ALPHA)
  summary(res)

  # Table of all genes, with the gene name and product, sorted by padj.
  res <- res[order(res$padj), ]
  table <- data.frame(gene_id = rownames(res), as.data.frame(res))
  table$name <- genes$name[match(table$gene_id, genes$gene_id)]
  table$product <- genes$product[match(table$gene_id, genes$gene_id)]
  write.table(table, file.path(OUTDIR, paste0(prep, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  table$prep <- prep
  all_tables[[prep]] <- table

  de <- table[!is.na(table$padj) & table$padj < ALPHA, ]
  cat("Genes with padj <", ALPHA, ":", paste(de$gene_id, collapse = ", "), "\n")

  obelisk <- table[table$gene_id == OBELISK, ]
  summary_rows[[prep]] <- data.frame(
    prep = prep,
    genes_tested = sum(!is.na(table$padj)),
    de = nrow(de),
    de_up = sum(de$log2FoldChange > 0),
    de_down = sum(de$log2FoldChange < 0),
    obelisk_baseMean = round(obelisk$baseMean, 1),
    obelisk_log2FC = round(obelisk$log2FoldChange, 2),
    obelisk_lfcSE = round(obelisk$lfcSE, 2),
    obelisk_padj = signif(obelisk$padj, 3)
  )
}

summary_table <- do.call(rbind, summary_rows)
write.table(summary_table, file.path(OUTDIR, "summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== Summary ===\n")
print(summary_table, row.names = FALSE)

# --- 3. Volcano plot -------------------------------------------------------------
volcano <- do.call(rbind, all_tables)
volcano <- volcano[!is.na(volcano$padj), ]
volcano$prep <- factor(volcano$prep, levels = PREPS)
volcano$de <- volcano$padj < ALPHA

plot <- ggplot(volcano, aes(x = log2FoldChange, y = -log10(padj), colour = de)) +
  geom_point(size = 1) +
  geom_hline(yintercept = -log10(ALPHA), linetype = "dashed") +
  geom_text(data = volcano[volcano$gene_id == OBELISK, ], label = "Obelisk-S.s",
            hjust = 1.15, colour = "black", size = 3) +
  scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = "red"),
                      name = paste("padj <", ALPHA)) +
  facet_wrap(~prep) +
  labs(x = "log2 fold change (ObP1 / ObN1)", y = "-log10(padj)") +
  theme_bw()
ggsave(file.path(OUTDIR, "volcano.png"), plot, width = 9, height = 3.5, dpi = 300)

# --- 4. PCA ----------------------------------------------------------------------
pca <- do.call(rbind, pca_tables)
pca$prep <- factor(pca$prep, levels = unique(pca$prep))

plot <- ggplot(pca, aes(x = PC1, y = PC2, colour = strain)) +
  geom_point(size = 3) +
  geom_text(aes(label = replicate), vjust = -1, show.legend = FALSE) +
  scale_y_continuous(expand = expansion(mult = 0.15)) +  # room for the labels
  facet_wrap(~prep, scales = "free") +
  theme_bw()
ggsave(file.path(OUTDIR, "pca.png"), plot, width = 9, height = 3.5, dpi = 300)
