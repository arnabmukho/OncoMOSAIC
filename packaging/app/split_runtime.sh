#!/usr/bin/env bash
# Move the large analysis engines out of the installer bundle into runtime packs and publish them:
#   java-<plat>  : jre/ + share/{gatk-package-local.jar,VarScan.jar,FastQC}
#   rmeth-<plat> : R/ + share/infinium
# The installer keeps the app, GUI and native tools; the engines download on first use.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOOLS=${1:?tools dir}; PLAT=${2:?linux-x64|windows-x64}; VER=${3:?version}
W=${RUNNER_TEMP:-/tmp}/rtpacks; rm -rf "$W"; mkdir -p "$W/java-$PLAT/share" "$W/rmeth-$PLAT/share"
mv "$TOOLS/jre" "$W/java-$PLAT/"
mv "$TOOLS/share/gatk-package-local.jar" "$TOOLS/share/VarScan.jar" "$TOOLS/share/FastQC" "$W/java-$PLAT/share/"
mv "$TOOLS/R" "$W/rmeth-$PLAT/"
mv "$TOOLS/share/infinium" "$W/rmeth-$PLAT/share/"
echo "runtime-$VER" > "$TOOLS/RUNTIME_TAG"
du -sh "$TOOLS" "$W"/* || true
export TITLE="OncoMOSAIC $VER analysis engines" NOTES="Java/GATK and R/minfi engines for OncoMOSAIC $VER. Downloaded automatically by the app on first use."
for p in java rmeth; do
  ( cd "$W" && rm -rf assets manifest-*.json && bash "$HERE/../reference/publish.sh" "$p-$PLAT" "$W" "runtime-$VER" )
done
