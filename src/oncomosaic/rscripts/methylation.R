# Illumina 450K / EPIC / EPICv2 IDAT -> QC -> normalisation -> beta and M values (GRCh38 probe coordinates).
suppressPackageStartupMessages({ library(minfi); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
sheet <- fread(args[1]); outdir <- args[2]; norm <- args[3]
detp <- as.numeric(args[4]); maxfail <- as.numeric(args[5])
apply_mask <- args[6] == "true"; drop_xy <- args[7] == "true"; seed <- as.integer(args[8])
infinium <- args[9]   # directory with <ARRAY>.hg38.manifest.tsv.gz and <ARRAY>.hg38.mask.tsv.gz
anno_lib <- if (length(args) >= 10) args[10] else ""   # optional: annotation packages needed by Funnorm
if (nzchar(anno_lib) && dir.exists(anno_lib)) .libPaths(c(anno_lib, .libPaths()))
set.seed(seed)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

rg <- read.metharray(sheet$idat_prefix, extended = TRUE, force = TRUE)
sampleNames(rg) <- sheet$sample
arr <- annotation(rg)[["array"]]
code <- switch(arr, IlluminaHumanMethylation450k = "HM450", IlluminaHumanMethylationEPIC = "EPIC",
               IlluminaHumanMethylationEPICv2 = "EPICv2", stop("unsupported array: ", arr))

# --- sample QC ---
p <- detectionP(rg)
failed <- colMeans(p > detp)
qc <- data.table(sample = names(failed), failed_probe_fraction = round(failed, 6), pass = failed <= maxfail)
fwrite(qc, file.path(outdir, "sample_qc.tsv"), sep = "\t", eol = "\n")
if (!any(qc$pass)) stop("all samples failed detection-P QC")
rg <- rg[, qc$pass]; p <- p[, qc$pass, drop = FALSE]

# --- normalisation ---
# Funnorm and quantile predict sex with minfi's k-means step, which fails for very small sets
# (e.g. one male + one female). Then minfi's own first-pass rule is used instead:
# median(chrY CN) - median(chrX CN) < -2 => female.
simple_sex <- function(rg) {
  gm <- mapToGenome(preprocessRaw(rg)); cn <- getCN(gm); ch <- as.character(seqnames(gm))
  x <- matrixStats::colMedians(cn[ch == "chrX", , drop = FALSE], na.rm = TRUE)
  y <- matrixStats::colMedians(cn[ch == "chrY", , drop = FALSE], na.rm = TRUE)
  ifelse(y - x < -2, "F", "M")
}
with_sex <- function(f) tryCatch(f(NULL), error = function(e) {
  message("minfi sex prediction failed (", conditionMessage(e), "); using the median chrY - chrX rule")
  f(simple_sex(rg))
})
used <- norm
if (norm == "funnorm" && ncol(rg) >= 2) {
  gr <- with_sex(function(sx) preprocessFunnorm(rg, sex = sx, verbose = FALSE))
  beta <- getBeta(gr); mval <- getM(gr)
} else if (norm == "quantile") {
  gr <- with_sex(function(sx) preprocessQuantile(rg, sex = sx, verbose = FALSE))
  beta <- getBeta(gr); mval <- getM(gr)
} else {
  if (norm == "funnorm") { used <- "noob (funnorm needs >= 2 samples)"; message("funnorm needs at least 2 samples; using noob") }
  ms <- switch(norm, noob = preprocessNoob(rg), funnorm = preprocessNoob(rg),
               swan = preprocessSWAN(rg), stop("unknown normalisation: ", norm))
  beta <- getBeta(ms, type = "Illumina"); mval <- getM(ms)
}

# --- probe filtering: detection P, hg38 masks (SNP / cross-reactive / non-unique), sex chromosomes ---
keep <- rownames(beta)
keep <- intersect(keep, rownames(p)[rowSums(p > detp) == 0])
man <- fread(file.path(infinium, paste0(code, ".hg38.manifest.tsv.gz")),
             select = c("Probe_ID", "CpG_chrm", "CpG_beg"))
# EPICv2 probe IDs carry a suffix (cg..._TC21); minfi uses the same IDs
man <- man[!is.na(CpG_chrm)]
if (apply_mask) {
  mask <- fread(file.path(infinium, paste0(code, ".hg38.mask.tsv.gz")), select = c("Probe_ID", "M_general"))
  keep <- setdiff(keep, mask[M_general == TRUE, Probe_ID])
}
keep <- intersect(keep, man$Probe_ID)
if (drop_xy) keep <- intersect(keep, man[!CpG_chrm %in% c("chrX", "chrY"), Probe_ID])
setkey(man, Probe_ID)
ann <- man[keep]
ord <- order(match(ann$CpG_chrm, paste0("chr", c(1:22, "X", "Y", "M"))), ann$CpG_beg)
ann <- ann[ord]; keep <- ann$Probe_ID

out <- function(m, f) fwrite(data.table(probe = keep, chr = ann$CpG_chrm, pos_hg38 = ann$CpG_beg + 1L,
                                        round(m[keep, , drop = FALSE], 6)), file.path(outdir, f), sep = "\t", eol = "\n")
out(beta, "beta_values.tsv")
out(mval, "m_values.tsv")
writeLines(c(paste("array:", arr), "genome: GRCh38", paste("normalisation:", used),
             paste("probes_kept:", length(keep)), paste("samples:", ncol(beta)),
             paste("R:", R.version.string), paste("minfi:", packageVersion("minfi"))),
           con <- file(file.path(outdir, "summary.txt"), "wb"), sep = "\n"); close(con)
