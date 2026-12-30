suppressPackageStartupMessages({
    library(DESeq2)
    library(tximport)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap)
})

a <- commandArgs(TRUE)
sheet <- a[1]; out <- a[2]; design <- as.formula(a[3]); ref <- a[4]; src <- a[5]; input <- a[6]; tx2gene_file <- a[7]
alpha <- 0.05
lfc_cut <- 1
dir.create(out, showWarnings = FALSE, recursive = TRUE)

ss <- read.csv(sheet, stringsAsFactors = FALSE, check.names = FALSE, strip.white = TRUE)
rownames(ss) <- ss$sample
meta <- ss[, setdiff(colnames(ss), c("sample", "fastq_1", "fastq_2")), drop = FALSE]
for (v in colnames(meta)) meta[[v]] <- factor(meta[[v]])
if (nzchar(ref)) meta$condition <- relevel(meta$condition, ref)
ref <- levels(meta$condition)[1]

if (src == "salmon") {
    files <- file.path(input, ss$sample, "quant.sf")
    names(files) <- ss$sample
    tx2gene <- read.delim(tx2gene_file, header = FALSE)
    txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
    write.csv(round(txi$abundance, 4), file.path(out, "gene_tpm.csv"))
    dds <- DESeqDataSetFromTximport(txi, meta, design)
} else {
    fc <- read.delim(input, comment.char = "#", check.names = FALSE)
    m <- as.matrix(fc[, -(1:6)])
    rownames(m) <- fc$Geneid
    colnames(m) <- sub("\\.bam$", "", basename(colnames(m)))
    dds <- DESeqDataSetFromMatrix(m[, ss$sample], meta, design)
}

keep <- rowSums(counts(dds) >= 10) >= min(table(meta$condition))
dds <- DESeq(dds[keep, ])
write.csv(counts(dds), file.path(out, "counts_raw.csv"))
write.csv(round(counts(dds, normalized = TRUE), 2), file.path(out, "counts_normalized.csv"))

vsd <- if (nrow(dds) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)
write.csv(round(assay(vsd), 4), file.path(out, "counts_vst.csv"))

pca <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pv <- round(100 * attr(pca, "percentVar"))
p <- ggplot(pca, aes(PC1, PC2, colour = condition, label = name)) +
    geom_point(size = 3) + geom_text_repel(size = 3, show.legend = FALSE) +
    labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) + theme_bw()
ggsave(file.path(out, "pca.pdf"), p, width = 6, height = 5)
ggsave(file.path(out, "pca.png"), p, width = 6, height = 5, dpi = 150)

d <- as.matrix(dist(t(assay(vsd))))
ann <- data.frame(condition = meta$condition, row.names = rownames(meta))
cond_cols <- scales::hue_pal()(nlevels(meta$condition))   # the same colours as the PCA
names(cond_cols) <- levels(meta$condition)
pheatmap(d, annotation_col = ann, annotation_colors = list(condition = cond_cols), filename = file.path(out, "sample_distances.pdf"), width = 7, height = 6)
pheatmap(d, annotation_col = ann, annotation_colors = list(condition = cond_cols), filename = file.path(out, "sample_distances.png"), width = 7, height = 6)

summ <- list()
for (lvl in setdiff(levels(meta$condition), ref)) {
    name <- paste0(lvl, "_vs_", ref)
    res <- results(dds, contrast = c("condition", lvl, ref), alpha = alpha)
    shr <- lfcShrink(dds, contrast = c("condition", lvl, ref), res = res, type = "ashr", quiet = TRUE)
    tab <- data.frame(gene = rownames(res), baseMean = res$baseMean, log2FoldChange = res$log2FoldChange,
                      lfcSE = res$lfcSE, log2FoldChange_shrunk = shr$log2FoldChange,
                      pvalue = res$pvalue, padj = res$padj)
    tab <- tab[order(tab$padj, na.last = TRUE), ]
    tab$significant <- !is.na(tab$padj) & tab$padj < alpha & abs(tab$log2FoldChange) >= lfc_cut
    write.csv(tab, file.path(out, paste0("de_", name, ".csv")), row.names = FALSE)
    write.csv(tab[tab$significant, ], file.path(out, paste0("de_", name, "_significant.csv")), row.names = FALSE)

    tab$dir <- ifelse(tab$significant, ifelse(tab$log2FoldChange > 0, "up", "down"), "ns")
    v <- ggplot(tab[!is.na(tab$padj), ], aes(log2FoldChange, -log10(padj), colour = dir)) +
        geom_point(size = 0.8, alpha = 0.7) +
        scale_colour_manual(values = c(up = "#c0392b", down = "#2471a3", ns = "grey70")) +
        geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = 2) + geom_hline(yintercept = -log10(alpha), linetype = 2) +
        labs(title = name, colour = NULL) + theme_bw()
    ggsave(file.path(out, paste0("volcano_", name, ".png")), v, width = 6, height = 5, dpi = 150)

    png(file.path(out, paste0("ma_", name, ".png")), width = 900, height = 750, res = 150)
    plotMA(shr, main = name, alpha = alpha)
    dev.off()

    summ[[name]] <- data.frame(contrast = name, genes_tested = sum(!is.na(res$padj)),
                               up = sum(tab$dir == "up"), down = sum(tab$dir == "down"))
}
write.csv(do.call(rbind, summ), file.path(out, "de_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
