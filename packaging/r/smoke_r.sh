#!/usr/bin/env bash
# Run the methylation script on minfiData 450K IDATs and print a checksum of beta values.
set -euo pipefail
T=$(cd "${1:?tools dir}" && pwd); HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../.." && pwd)
case "$(uname -s)" in
  MINGW*|MSYS*) P() { cygpath -m "$1"; }
    RE() { "$T/R/bin/x64/Rscript.exe" --vanilla -e "$@"; }
    RF() { local f=$1; shift; "$T/R/bin/x64/Rscript.exe" --vanilla "$f" "$@"; } ;;
  *) P() { echo "$1"; }
    RO="--no-echo --no-save --no-restore --no-init-file --no-environ"
    RE() { "$T/R/lib/R/bin/R" $RO -e "$@"; }
    RF() { local f=$1; shift; "$T/R/lib/R/bin/R" $RO --file="$f" --args "$@"; } ;;
esac
W=$(mktemp -d); mkdir -p "$W/lib"
RE "options(repos=c(CRAN='https://cloud.r-project.org')); BiocManager::install('minfiData', lib='$(P "$W/lib")', ask=FALSE, update=FALSE, version='3.20')"
RE "suppressMessages(library(minfi)); .libPaths(c('$(P "$W/lib")', .libPaths())); d <- system.file('extdata', package='minfiData'); s <- read.metharray.sheet(d); write.table(data.frame(sample=s\$Sample_Name, type=ifelse(s\$status=='cancer','tumor','normal'), idat_prefix=gsub('[\\\\]','/',s\$Basename)), '$(P "$W/sheet.tsv")', sep='\t', quote=FALSE, row.names=FALSE)" 2>&1 | tail -3
RF "$(P "$ROOT/src/oncomosaic/rscripts/methylation.R")" \
  "$(P "$W/sheet.tsv")" "$(P "$W/out")" noob 0.01 0.1 true false 42 "$(P "$T/share/infinium")"
cat "$W/out/summary.txt"
head -3 "$W/out/beta_values.tsv" | cut -c1-120
md5sum "$W/out/beta_values.tsv" | cut -d' ' -f1 | tee -a "${CHECKSUMS:-/dev/null}" | sed 's/^/beta_values  /'
md5sum "$W/out/m_values.tsv" | cut -d' ' -f1 | tee -a "${CHECKSUMS:-/dev/null}" | sed 's/^/m_values  /'
echo R_SMOKE_OK
[ -n "${BETA_COPY:-}" ] && cp "$W/out/beta_values.tsv" "$BETA_COPY"
# Funnorm with the optional 'methanno' annotation library (shipped as a separate reference pack)
RF "$(P "$ROOT/src/oncomosaic/rscripts/methylation.R")" \
  "$(P "$W/sheet.tsv")" "$(P "$W/out_fn")" funnorm 0.01 0.1 true false 42 "$(P "$T/share/infinium")" "$(P "$T/../methanno/library")"
grep -E "normalisation|probes_kept" "$W/out_fn/summary.txt"
# Differential expression on simulated counts: DESeq2, edgeR, limma-voom with plots
RE "set.seed(1); n<-2000; mu<-rgamma(n,2,0.02); fc<-c(rep(4,40),rep(0.25,40),rep(1,n-80)); m<-sapply(1:6,function(j) rnbinom(n,mu=mu*(if(j>3) fc else 1),size=10)); colnames(m)<-paste0('S',1:6); write.table(data.frame(gene_id=paste0('G',1:n),gene_name=paste0('g',1:n),m),'$(P "$W/counts.tsv")',sep='\t',quote=FALSE,row.names=FALSE); write.table(data.frame(sample=paste0('S',1:6),group=rep(c('normal','tumor'),each=3)),'$(P "$W/design.tsv")',sep='\t',quote=FALSE,row.names=FALSE)"
RF "$(P "$ROOT/src/oncomosaic/rscripts/deg.R")" "$(P "$W/counts.tsv")" "$(P "$W/design.tsv")" "$(P "$W/deg")" deseq2,edger,limma normal 0.05 1 10 50 0.4 42
for f in DESeq2_results.tsv edgeR_results.tsv limma_voom_results.tsv DESeq2_volcano.png top_DEG_heatmap.png PCA.png method_overlap.tsv; do test -s "$W/deg/$f" || { echo "missing $f"; exit 1; }; done
RE "suppressMessages(library(maftools)); cat('maftools', as.character(packageVersion('maftools')), '\n')"
echo DEG_SMOKE_OK
