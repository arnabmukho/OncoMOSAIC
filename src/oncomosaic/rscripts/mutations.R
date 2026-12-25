# Cohort mutation plots with maftools: summary, oncoplot, Ti/Tv, lollipops, VAF, interactions, TMB.
# args: cohort.maf outdir top_n capture_mb seed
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
maf_f <- a[1]; out <- a[2]; topn <- as.integer(a[3]); mb <- as.numeric(a[4]); set.seed(as.integer(a[5]))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(maftools))
log <- character()
note <- function(...) { m <- sprintf(...); log <<- c(log, m); message(m) }
png2 <- function(f, w = 2200, h = 1500) png(file.path(out, f), width = w, height = h, res = 220)
safe <- function(name, expr) tryCatch({ expr; note("%s: ok", name) },
                                      error = function(e) { try(dev.off(), silent = TRUE); note("%s: skipped (%s)", name, conditionMessage(e)) })

# A valid outcome (small panel, quiet tumour): no coding mutation to plot. Report it and exit cleanly.
m <- tryCatch(read.maf(maf_f, verbose = FALSE), error = function(e) {
  if (!grepl("non-synonymous", conditionMessage(e))) stop(e)
  d <- tryCatch(read.delim(maf_f, comment.char = "#", quote = ""), error = function(e2) data.frame())
  note("samples: %d; variants: %d (none non-synonymous)", length(unique(d$Tumor_Sample_Barcode)), nrow(d))
  note("no non-synonymous somatic mutations: oncoplot and mutation plots skipped")
  if (nrow(d)) wtab(as.data.frame(table(Variant_Classification = d$Variant_Classification)),
                    file.path(out, "variant_classes.tsv"))
  wlines(log, file.path(out, "SUMMARY.txt")); quit(save = "no", status = 0)
})
nsamp <- as.numeric(m@summary[ID == "Samples", summary])
note("samples: %d; variants (non-synonymous): %d", nsamp, nrow(m@data))
wtab(getGeneSummary(m), file.path(out, "gene_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
wtab(getSampleSummary(m), file.path(out, "sample_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

safe("MAF summary", { png2("maf_summary.png"); plotmafSummary(m, addStat = "median", dashboard = TRUE, titvRaw = FALSE); dev.off() })
safe("oncoplot", { png2("oncoplot.png", 2400, 1800); oncoplot(m, top = topn, draw_titv = TRUE, showTumorSampleBarcodes = nsamp <= 30); dev.off() })
safe("Ti/Tv", { t <- titv(m, plot = FALSE, useSyn = TRUE); png2("titv.png"); plotTiTv(t); dev.off()
                wtab(t$fraction.contribution, file.path(out, "titv_fraction.tsv"), sep = "\t", quote = FALSE, row.names = FALSE) })
genes <- head(getGeneSummary(m)$Hugo_Symbol, 5)
for (g in genes) safe(paste("lollipop", g), { png2(sprintf("lollipop_%s.png", g), 2200, 1100)
  lollipopPlot(m, gene = g, AACol = "HGVSp_Short", showMutationRate = TRUE, labelPos = "all"); dev.off() })
safe("VAF", { png2("vaf.png"); plotVaf(m, vafCol = "t_vaf", top = min(10, length(genes) * 2)); dev.off() })
if (nsamp >= 3) safe("somatic interactions", { png2("somatic_interactions.png", 2000, 2000); somaticInteractions(m, top = min(25, topn), pvalue = c(0.05, 0.1)); dev.off() })
safe("TMB", { t <- tmb(m, captureSize = mb, logScale = TRUE); dev.off()
              wtab(t, file.path(out, "tmb.tsv"), sep = "\t", quote = FALSE, row.names = FALSE) })
safe("TCGA comparison", { png2("tcga_comparison.png", 2400, 1200); tcgaCompare(m, capture_size = mb, logscale = TRUE); dev.off() })
safe("drug-gene interactions", { d <- drugInteractions(m, fontSize = 0.75, plotType = "bar"); dev.off()
  png2("druggable_categories.png"); drugInteractions(m, fontSize = 0.75); dev.off() })
safe("oncogenic pathways", { png2("oncogenic_pathways.png"); pws <- pathways(m, plotType = "treemap"); dev.off() })
wlines(log, file.path(out, "SUMMARY.txt"))
