#!/usr/bin/env bash
# Run the methylation script on minfiData 450K IDATs and print a checksum of beta values.
set -euo pipefail
T=$(cd "${1:?tools dir}" && pwd); HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../.." && pwd)
case "$(uname -s)" in MINGW*|MSYS*) R="$T/R/bin/x64/R.exe"; P() { cygpath -w "$1"; } ;;
  *) export R_HOME="$T/R/lib/R" LD_LIBRARY_PATH="$T/R/lib/R/lib"; R="$R_HOME/bin/R"; P() { echo "$1"; } ;; esac
W=$(mktemp -d); mkdir -p "$W/lib"
"$R" --no-echo --vanilla -e "options(repos=c(CRAN='https://cloud.r-project.org')); BiocManager::install('minfiData', lib='$(P "$W/lib")', ask=FALSE, update=FALSE, version='3.20')"
"$R" --no-echo --vanilla -e ".libPaths(c('$(P "$W/lib")', .libPaths())); d <- system.file('extdata', package='minfiData'); s <- read.metharray.sheet(d); write.table(data.frame(sample=s\$Sample_Name, type=ifelse(s\$status=='cancer','tumor','normal'), idat_prefix=gsub('\\\\\\\\','/',s\$Basename)), '$(P "$W/sheet.tsv")', sep='\t', quote=FALSE, row.names=FALSE)" -e "suppressMessages(library(minfi))" 2>&1 | tail -3
"$R" --no-echo --no-restore --vanilla --file="$(P "$ROOT/src/oncomosaic/rscripts/methylation.R")" --args \
  "$(P "$W/sheet.tsv")" "$(P "$W/out")" noob 0.01 0.1 true false 42 "$(P "$T/share/infinium")"
cat "$W/out/summary.txt"
head -3 "$W/out/beta_values.tsv" | cut -c1-120
md5sum "$W/out/beta_values.tsv" | cut -d' ' -f1 | tee -a "${CHECKSUMS:-/dev/null}" | sed 's/^/beta_values  /'
md5sum "$W/out/m_values.tsv" | cut -d' ' -f1 | tee -a "${CHECKSUMS:-/dev/null}" | sed 's/^/m_values  /'
echo R_SMOKE_OK
