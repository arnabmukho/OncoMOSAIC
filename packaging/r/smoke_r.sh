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
