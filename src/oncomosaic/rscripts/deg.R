# Differential expression: DESeq2, edgeR (QL / exact), limma-voom; plots and tables.
# args: counts.tsv design.tsv outdir methods(csv) reference fdr min_abs_lfc min_count top_n bcv seed
# Identical output on every OS: round doubles to 10 significant digits (removes
# last-bit libm noise) and always write "\n" line endings (Windows text mode adds CR).
wtab <- function(x, file, ...) {
  x <- as.data.frame(x, check.names = FALSE)
  for (j in seq_along(x)) if (is.double(x[[j]])) x[[j]] <- signif(x[[j]], 10)
  con <- file(file, "wb"); on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n")
}
wlines <- function(txt, file) { con <- file(file, "wb"); on.exit(close(con)); writeLines(txt, con, sep = "\n") }

a <- commandArgs(trailingOnly = TRUE)
counts_f <- a[1]; design_f <- a[2]; out <- a[3]
methods <- strsplit(a[4], ",")[[1]]; ref <- a[5]
fdr <- as.numeric(a[6]); lfc <- as.numeric(a[7]); minc <- as.numeric(a[8])
topn <- as.integer(a[9]); bcv <- as.numeric(a[10]); set.seed(as.integer(a[11]))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({ library(edgeR); library(limma) })

raw <- read.delim(counts_f, check.names = FALSE, stringsAsFactors = FALSE)
des <- read.delim(design_f, stringsAsFactors = FALSE)
des <- des[des$sample %in% colnames(raw), , drop = FALSE]
cnt <- as.matrix(raw[, des$sample, drop = FALSE]); storage.mode(cnt) <- "integer"
rownames(cnt) <- raw$gene_id; gname <- setNames(raw$gene_name, raw$gene_id)
grp <- factor(des$group)
if (nlevels(grp) < 2) { wlines("DEG skipped: needs two groups", file.path(out, "SUMMARY.txt")); quit(save = "no") }
if (ref %in% levels(grp)) grp <- relevel(grp, ref)
lv <- levels(grp); contrast <- paste(lv[2], "vs", lv[1])
reps <- min(table(grp))
keep <- rowSums(cnt >= minc) >= max(1, reps)
cnt <- cnt[keep, , drop = FALSE]
summ <- c(sprintf("contrast: %s (reference %s)", contrast, lv[1]),
          sprintf("samples: %d; genes tested: %d; smallest group: %d", ncol(cnt), nrow(cnt), reps))

pal <- c(up = "#e4572e", down = "#3a86c8", ns = "#b9b4a8")
png2 <- function(f, w = 1800, h = 1500) png(file.path(out, f), width = w, height = h, res = 220)

# ---- sample-level QC plots (shared) ----
dge <- calcNormFactors(DGEList(cnt, group = grp))
alc <- setNames(aveLogCPM(dge), rownames(dge))
lcpm <- cpm(dge, log = TRUE, prior.count = 2)
wtab(data.frame(gene_id = rownames(lcpm), gene_name = gname[rownames(lcpm)], lcpm, check.names = FALSE),
            file.path(out, "logCPM_normalised.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
gcol <- setNames(c("#3a86c8", "#e4572e", "#2a9d8f", "#8f63e8", "#e0a526")[seq_along(lv)], lv)
if (ncol(lcpm) >= 3) {
  pc <- prcomp(t(lcpm[order(-apply(lcpm, 1, var))[1:min(500, nrow(lcpm))], ]))
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  png2("PCA.png"); par(mar = c(5, 5, 3, 1))
  plot(pc$x[, 1:2], pch = 21, bg = gcol[as.character(grp)], cex = 2, xlab = sprintf("PC1 (%s%%)", ve[1]),
       ylab = sprintf("PC2 (%s%%)", ve[2]), main = "PCA (top 500 variable genes)")
  text(pc$x[, 1:2], colnames(lcpm), pos = 3, cex = .7); legend("topright", lv, pt.bg = gcol, pch = 21, bty = "n")
  dev.off()
}
if (ncol(lcpm) >= 2) {
  d <- as.matrix(dist(t(lcpm)))
  png2("sample_distance_heatmap.png")
  heatmap(d, symm = TRUE, col = colorRampPalette(c("#14213d", "#3a86c8", "#fffdf8"))(64),
          ColSideColors = gcol[as.character(grp)], RowSideColors = gcol[as.character(grp)], margins = c(9, 9),
          main = "Sample distances (logCPM)")
  dev.off()
}

volcano <- function(tab, name) {
  sig <- ifelse(tab$padj < fdr & tab$log2FC >= lfc, "up", ifelse(tab$padj < fdr & tab$log2FC <= -lfc, "down", "ns"))
  sig[is.na(sig)] <- "ns"
  y <- -log10(pmax(tab$pvalue, 1e-300))
  png2(paste0(name, "_volcano.png")); par(mar = c(5, 5, 3, 1))
  plot(tab$log2FC, y, pch = 16, cex = .5, col = pal[sig], xlab = "log2 fold change", ylab = "-log10 p",
       main = sprintf("%s: %s  (up %d, down %d)", name, contrast, sum(sig == "up"), sum(sig == "down")))
  abline(v = c(-lfc, lfc), h = -log10(max(tab$pvalue[tab$padj < fdr], 1e-300, na.rm = TRUE)), lty = 2, col = "grey60")
  top <- head(order(tab$pvalue), 15); text(tab$log2FC[top], y[top], tab$gene_name[top], cex = .55, pos = 3)
  dev.off()
  png2(paste0(name, "_MA.png")); par(mar = c(5, 5, 3, 1))
  plot(tab$log2CPM, tab$log2FC, pch = 16, cex = .45, col = pal[sig], xlab = "mean log2 CPM",
       ylab = "log2 fold change", main = paste(name, "MA plot")); abline(h = 0, col = "grey40")
  dev.off()
  sig
}
save_tab <- function(tab, name) {
  for (j in c("log2FC", "log2CPM", "pvalue", "padj")) if (j %in% names(tab)) tab[[j]] <- signif(tab[[j]], 10)
  tab <- tab[order(tab$pvalue, tab$gene_id), ]
  wtab(tab, file.path(out, paste0(name, "_results.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  s <- volcano(tab, name)
  sel <- tab[!is.na(tab$padj) & tab$padj < fdr & abs(tab$log2FC) >= lfc, ]
  wtab(sel, file.path(out, paste0(name, "_significant.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  summ <<- c(summ, sprintf("%s: %d significant (FDR < %g, |log2FC| >= %g): %d up, %d down",
                           name, nrow(sel), fdr, lfc, sum(sel$log2FC > 0), sum(sel$log2FC < 0)))
  sel$gene_id
}
mk <- function(ids, lfcv, p, padj) data.frame(gene_id = ids, gene_name = gname[ids], log2FC = lfcv,
  log2CPM = unname(alc[ids]), pvalue = p, padj = padj, stringsAsFactors = FALSE)

sets <- list()
if (reps < 2) {
  summ <- c(summ, sprintf("no replicates: edgeR exact test with fixed BCV %.2f only (DESeq2/limma need >= 2 per group)", bcv))
  et <- exactTest(dge, dispersion = bcv^2)$table
  sets$edgeR <- save_tab(mk(rownames(et), et$logFC, et$PValue, p.adjust(et$PValue, "BH")), "edgeR")
} else {
  design <- model.matrix(~grp)
  if ("deseq2" %in% methods) {
    suppressPackageStartupMessages(library(DESeq2))
    dds <- DESeq(DESeqDataSetFromMatrix(cnt, data.frame(grp = grp), ~grp), quiet = TRUE)
    r <- results(dds, contrast = c("grp", lv[2], lv[1]))
    sets$DESeq2 <- save_tab(mk(rownames(r), r$log2FoldChange, r$pvalue, r$padj), "DESeq2")
    wtab(data.frame(gene_id = rownames(dds), counts(dds, normalized = TRUE), check.names = FALSE),
                file.path(out, "DESeq2_normalised_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  if ("edger" %in% methods) {
    y <- estimateDisp(dge, design); fit <- glmQLFit(y, design); q <- glmQLFTest(fit, coef = 2)$table
    sets$edgeR <- save_tab(mk(rownames(q), q$logFC, q$PValue, p.adjust(q$PValue, "BH")), "edgeR")
  }
  if ("limma" %in% methods) {
    v <- voom(dge, design); f <- eBayes(lmFit(v, design)); t <- topTable(f, coef = 2, n = Inf, sort.by = "none")
    sets$limma_voom <- save_tab(mk(rownames(t), t$logFC, t$P.Value, t$adj.P.Val), "limma_voom")
  }
}

# ---- heatmap of top DEGs (first method's ranking, z-scored logCPM) ----
first <- names(sets)[1]
if (!is.null(first)) {
  tab <- read.delim(file.path(out, paste0(first, "_results.tsv")), stringsAsFactors = FALSE)
  ids <- head(tab$gene_id, topn); m <- lcpm[ids, , drop = FALSE]
  if (ncol(m) >= 2 && nrow(m) >= 2) {
    z <- t(scale(t(m))); z[is.na(z)] <- 0; rownames(z) <- gname[ids]
    png2("top_DEG_heatmap.png", 1800, 2400)
    heatmap(z, scale = "none", col = colorRampPalette(c("#3a86c8", "#fffdf8", "#e4572e"))(64),
            ColSideColors = gcol[as.character(grp)], margins = c(9, 7), cexRow = .6,
            main = sprintf("Top %d genes (%s), z-scored logCPM", length(ids), first))
    dev.off()
  }
}
if (length(sets) > 1) {
  all <- sort(unique(unlist(sets)))
  ov <- data.frame(gene_id = all, gene_name = gname[all], sapply(sets, function(s) all %in% s), check.names = FALSE)
  wtab(ov, file.path(out, "method_overlap.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  summ <- c(summ, sprintf("significant in all methods: %d", sum(rowSums(ov[, -(1:2), drop = FALSE]) == length(sets))))
}
wlines(summ, file.path(out, "SUMMARY.txt")); cat(summ, sep = "\n")
