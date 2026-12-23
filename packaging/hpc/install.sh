#!/usr/bin/env bash
# OncoMOSAIC command-line install for Linux servers and HPC clusters. No root needed.
#   curl -fsSL https://github.com/arnabmukho/OncoMOSAIC/releases/latest/download/install.sh | bash
#   bash install.sh [--prefix ~/oncomosaic] [--version 0.1.5] [--data /project/shared/oncomosaic]
set -euo pipefail
PREFIX="$HOME/oncomosaic"; VER=latest; DATA=""
while [ $# -gt 0 ]; do case "$1" in
  --prefix) PREFIX=$2; shift 2;; --version) VER=$2; shift 2;; --data) DATA=$2; shift 2;;
  *) echo "unknown option $1"; exit 1;; esac; done
REPO=arnabmukho/OncoMOSAIC
if [ "$VER" = latest ]; then
  VER=$(curl -fsSL https://api.github.com/repos/$REPO/releases/latest | grep -m1 '"tag_name"' | sed 's/.*"v\([^"]*\)".*/\1/')
fi
URL=https://github.com/$REPO/releases/download/v$VER/oncomosaic-$VER-linux-x64-cli.tar.gz
echo "Installing OncoMOSAIC $VER into $PREFIX"
mkdir -p "$PREFIX" && cd "$PREFIX"
curl -fL --retry 5 -C - -o oncomosaic.tgz "$URL"
rm -rf "app-$VER" && mkdir "app-$VER" && tar -xzf oncomosaic.tgz -C "app-$VER" --strip-components=1 && rm oncomosaic.tgz
mkdir -p bin && ln -sfn "$PREFIX/app-$VER/oncomosaic-cli" bin/oncomosaic
RC="$HOME/.bashrc"
grep -q "$PREFIX/bin" "$RC" 2>/dev/null || echo "export PATH=\"$PREFIX/bin:\$PATH\"" >> "$RC"
[ -n "$DATA" ] && { grep -q ONCOMOSAIC_HOME "$RC" 2>/dev/null || echo "export ONCOMOSAIC_HOME=\"$DATA\"" >> "$RC"; export ONCOMOSAIC_HOME="$DATA"; }
export PATH="$PREFIX/bin:$PATH"
oncomosaic --version >/dev/null && oncomosaic check || true
cat <<MSG

OncoMOSAIC $VER installed.  Open a new shell (or: source ~/.bashrc), then:

  oncomosaic examples                        # example commands for every analysis
  oncomosaic setup --all                     # download engines + GRCh38/GENCODE now (optional)
  oncomosaic example --dir ~/om_example      # small real tumor/normal data set
  oncomosaic run ~/om_example/samplesheet.csv --bed ~/om_example/targets.bed -o ~/om_example/results
  oncomosaic submit samples.csv -o results --scheduler slurm --partition compute --threads 32 --memory 64

Shared lab install: set ONCOMOSAIC_HOME to a project folder (or re-run with --data DIR) and run
'oncomosaic setup --all' once; everyone then reads the same reference and engines.
MSG
