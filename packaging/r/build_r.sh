#!/usr/bin/env bash
# Portable R + minfi runtime, same R / Bioconductor / CRAN snapshot on Linux and Windows.
set -euo pipefail
OUT=${1:?out}; mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
R_VER=4.4.2; BIOC=3.20; SNAP=2024-12-01
case "$(uname -s)" in MINGW*|MSYS*) WIN=1 ;; *) WIN=0 ;; esac
W=$(mktemp -d)
if [ $WIN = 1 ]; then
  curl -fsSL --retry 5 -o "$W/r.exe" https://cran.r-project.org/bin/windows/base/old/$R_VER/R-$R_VER-win.exe
  "$W/r.exe" //VERYSILENT //SUPPRESSMSGBOXES //CURRENTUSER //NOICONS //DIR="$(cygpath -w "$OUT/R")" //COMPONENTS=main,x64
  for i in $(seq 60); do [ -f "$OUT/R/bin/x64/R.exe" ] && break; sleep 5; done
  # Rtools (build-time only) for the few CRAN packages without Windows binaries, e.g. restfulr
  if [ ! -d /c/rtools44 ]; then
    curl -fsSL --retry 5 -o "$W/rtools.exe" https://cran.r-project.org/bin/windows/Rtools/rtools44/files/rtools44-6459-6401.exe
    "$W/rtools.exe" //VERYSILENT //SUPPRESSMSGBOXES //DIR=C:\\rtools44
  fi
  R=("$OUT/R/bin/x64/Rscript.exe" --vanilla); REPO="https://packagemanager.posit.co/cran/$SNAP"; TYPE=both; NCPU=1
else
  . /etc/os-release
  if [ "${ID_LIKE:-$ID}" != "${ID_LIKE#*rhel}" ] || [ "$ID" = almalinux ] || [ "$ID" = rocky ]; then
    curl -fsSL --retry 5 -o "$W/r.rpm" https://cdn.rstudio.com/r/centos-8/pkgs/R-${R_VER}-1-1.x86_64.rpm
    dnf install -y "$W/r.rpm"; PLAT=centos8
  else
    curl -fsSL --retry 5 -o "$W/r.deb" https://cdn.posit.co/r/ubuntu-2204/pkgs/r-${R_VER}_1_amd64.deb
    sudo apt-get install -y "$W/r.deb"; PLAT=jammy
  fi
  SUDO=$(command -v sudo || true)
  $SUDO chown -R "$(id -u):$(id -g)" /opt/R/$R_VER
  R=(/opt/R/$R_VER/bin/R --no-echo --vanilla); REPO="https://packagemanager.posit.co/cran/__linux__/$PLAT/$SNAP"; TYPE=source; NCPU=4
fi
"${R[@]}" -e "options(install.packages.compile.from.source='always')

options(repos=c(CRAN='$REPO'), Ncpus=$NCPU)
lib <- .Library
install.packages(c('BiocManager','data.table'), lib=lib, type='$TYPE')
BiocManager::install(version='$BIOC', ask=FALSE, update=FALSE, lib=lib)
BiocManager::install(c('minfi','IlluminaHumanMethylation450kmanifest','IlluminaHumanMethylation450kanno.ilmn12.hg19',
  'IlluminaHumanMethylationEPICmanifest','IlluminaHumanMethylationEPICanno.ilm10b4.hg19',
  'IlluminaHumanMethylationEPICv2manifest','IlluminaHumanMethylationEPICv2anno.20a1.hg38',
  'DESeq2','edgeR','limma','maftools','R.utils'),
  ask=FALSE, update=FALSE, lib=lib, type='$TYPE')
# preprocessCore's pthread code fails (pthread_create EINVAL) on recent glibc; single-threaded is
# the upstream-recommended build and also keeps Funnorm/quantile output identical everywhere.
if (.Platform[['OS.type']] == 'unix') BiocManager::install('preprocessCore', ask=FALSE, update=FALSE, force=TRUE,
  lib=lib, type='source', configure.args='--disable-threading')
suppressPackageStartupMessages(library(minfi)); cat('minfi', as.character(packageVersion('minfi')), '\n')
"
# Copy into the bundle and make it relocatable (launcher computes R_HOME from its own location)
if [ $WIN = 0 ]; then
  cp -a /opt/R/$R_VER "$OUT/R"
  RH="$OUT/R/lib/R"
  for f in "$RH/bin/R" "$OUT/R/bin/R"; do
    sed -i -e 's|^R_HOME_DIR=.*|R_HOME_DIR="$(cd "$(dirname "$(readlink -f "$0")")/.." \&\& pwd)"|' \
           -e "s|/opt/R/$R_VER/lib/R|\${R_HOME_DIR}|g" "$f"
  done
  sed -i "s|/opt/R/$R_VER/lib/R|\${R_HOME}|g" "$RH/etc/Renviron" "$RH/etc/ldpaths"
  # Use R's own reference BLAS (some R packages re-point libRblas.so at the system OpenBLAS): this keeps
  # the bundle self-contained and gives the same numbers as the Windows build.
  [ -f "$RH/lib/libRblas.so.keep" ] && cp --remove-destination "$RH/lib/libRblas.so.keep" "$RH/lib/libRblas.so"
  # Any symlink that escapes the bundle is replaced by the file it points to.
  find "$OUT/R" -type l | while read -r l; do t=$(readlink -f "$l" || true)
    case "$t" in "$OUT"/*) ;; *) [ -e "$t" ] && cp --remove-destination -L "$t" "$l" ;; esac; done
  # sed lives in /usr/bin or /bin depending on the distribution
  sed -i 's|^SED=/usr/bin/sed|SED=sed|' "$RH/bin/R"
  rm -f "$OUT/R/bin/R"; ln -s ../lib/R/bin/R "$OUT/R/bin/R"
  $SUDO rm -rf /opt/R/$R_VER                   # prove the bundle does not depend on the build prefix
fi
# Bundle shared libraries R needs that are not part of glibc (Linux AppImage portability)
if [ $WIN = 0 ]; then
  { find "$OUT/R" -name '*.so*' -o -path '*/bin/exec/R' | xargs ldd 2>/dev/null || true; } | awk '$3 ~ /^\// {print $3}' | sort -u \
    | grep -vE '/(libc|libm|libdl|libpthread|librt|ld-linux|libgcc_s|libstdc\+\+|libR|libRblas|libRlapack)[.-]' \
    | { grep -v "$OUT" || true; } | xargs -r -I{} cp -n -L {} "$OUT/R/lib/R/lib/"
  # Link every R binary to the bundled libraries through RPATH ($ORIGIN-relative) instead of putting them on
  # LD_LIBRARY_PATH, where they would leak into system tools (sed, coreutils) on newer distributions.
  find "$OUT/R/lib/R" -type f \( -name '*.so' -o -name '*.so.*' -o -path '*/bin/exec/R' \) | while read -r f; do
    head -c4 "$f" | grep -q ELF || continue
    rel=$(realpath --relative-to="$(dirname "$f")" "$OUT/R/lib/R/lib")
    patchelf --set-rpath "\$ORIGIN/$rel" "$f"
  done
  # Minimal distributions (Fedora, RHEL, openSUSE, Arch containers) ship without /usr/bin/which, which
  # base R's Sys.which() calls while 'utils' loads. Replace it with an equivalent pure-R PATH search.
  cat >> "$OUT/R/lib/R/etc/Rprofile.site" <<'RPS'
local({
  sys_which <- function(names) {
    res <- character(length(names)); names(res) <- names
    dirs <- strsplit(Sys.getenv("PATH"), .Platform$path.sep, fixed = TRUE)[[1]]
    for (i in seq_along(names)) {
      n <- names[i]
      if (is.na(n) || !nzchar(n)) next
      cands <- if (grepl("/", n, fixed = TRUE)) n else file.path(dirs[nzchar(dirs)], n)
      for (f in cands) if (file.exists(f) && !dir.exists(f) && file.access(f, 1L) == 0L) { res[i] <- f; break }
    }
    res
  }
  for (e in list(baseenv(), .BaseNamespaceEnv)) {
    unlockBinding("Sys.which", e); assign("Sys.which", sys_which, envir = e); lockBinding("Sys.which", e)
  }
})
RPS
  cat > "$OUT/R/lib/R/etc/ldpaths" <<'LDP'
## OncoMOSAIC: bundled libraries are found through RPATH; leave the caller's LD_LIBRARY_PATH untouched.
: ${JAVA_HOME=}
: ${R_JAVA_LD_LIBRARY_PATH=}
R_LD_LIBRARY_PATH="${LD_LIBRARY_PATH}"
LDP
fi
# ---- size: keep only what is needed at run time ----
LIBDIR=$([ $WIN = 1 ] && echo "$OUT/R/library" || echo "$OUT/R/lib/R/library")
# 2) documentation, headers, tests, static libraries and header-only packages
for p in "$LIBDIR"/*; do
  rm -rf "$p"/{doc,help,html,include,tests,unitTests,demo,examples,extdata/*.pdf} 2>/dev/null || true
  find "$p" -name '*.a' -delete 2>/dev/null || true
done
rm -rf "$LIBDIR"/BH
[ $WIN = 1 ] && rm -rf "$OUT/R"/{doc,Tcl,tests,include} || rm -rf "$OUT/R/lib/R"/{doc,include,tests}
du -sh "$OUT/R" 2>/dev/null || true
# GRCh38 probe manifests and masks
mkdir -p "$OUT/share/infinium"
for a in HM450 EPIC EPICv2; do for k in manifest mask; do
  curl -fsSL --retry 5 -o "$OUT/share/infinium/$a.hg38.$k.tsv.gz" \
    "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/$a/$a.hg38.$k.tsv.gz"
done; done
echo "R runtime ready in $OUT"
