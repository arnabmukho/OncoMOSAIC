#!/usr/bin/env Rscript
# Illumina 450K / EPIC / EPICv2 IDAT -> QC -> normalisation -> beta and M values.
suppressPackageStartupMessages({ library(minfi); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
sheet <- fread(args[1]); outdir <- args[2]; norm <- args[3]
detp <- as.numeric(args[4]); maxfail <- as.numeric(args[5])
drop_snp <- args[6] == "true"; drop_xy <- args[7] == "true"; seed <- as.integer(args[8])
set.seed(seed)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

rg <- read.metharray(sheet$idat_prefix, extended = TRUE, force = TRUE)
sampleNames(rg) <- sheet$sample
p <- detectionP(rg)
failed <- colMeans(p > detp)
fwrite(data.table(sample = names(failed), failed_fraction = failed), file.path(outdir, "sample_qc.tsv"), sep = "\t")
keep <- failed <= maxfail
if (!any(keep)) stop("all samples failed detection-P QC")
rg <- rg[, keep]; p <- p[, keep, drop = FALSE]

ms <- switch(norm,
  noob     = preprocessNoob(rg),
  funnorm  = if (ncol(rg) >= 2) preprocessFunnorm(rg) else preprocessNoob(rg),
  quantile = preprocessQuantile(rg),
  swan     = preprocessSWAN(rg),
  stop("unknown normalisation: ", norm))
gr <- if (is(ms, "GenomicRatioSet")) ms else ratioConvert(mapToGenome(ms))
if (drop_snp) gr <- dropLociWithSnps(gr, snps = c("SBE", "CpG"), maf = 0)
p <- p[intersect(rownames(p), rownames(gr)), , drop = FALSE]
gr <- gr[rownames(p)[rowSums(p > detp) == 0], ]
if (drop_xy) gr <- gr[!(as.character(seqnames(gr)) %in% c("chrX", "chrY")), ]

beta <- getBeta(gr); m <- getM(gr)
ann <- as.data.frame(getAnnotation(gr))[, c("chr", "pos")]
fwrite(data.table(probe = rownames(beta), ann, round(beta, 6)), file.path(outdir, "beta_values.tsv"), sep = "\t")
fwrite(data.table(probe = rownames(m), ann, round(m, 6)), file.path(outdir, "m_values.tsv"), sep = "\t")
writeLines(c(paste("array:", annotation(rg)[["array"]]), paste("normalisation:", norm),
             paste("probes:", nrow(beta)), paste("samples:", ncol(beta))), file.path(outdir, "summary.txt"))
