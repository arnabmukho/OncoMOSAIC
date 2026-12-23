#!/usr/bin/env bash
# dist/OncoMOSAIC  ->  release/OncoMOSAIC-<ver>-x86_64.AppImage  +  release/oncomosaic_<ver>_amd64.deb
set -euo pipefail
VER=${1:?version}; ROOT=$(pwd); APP=$ROOT/dist/OncoMOSAIC; mkdir -p release
# ---- AppImage ----
AD=$ROOT/build/AppDir; rm -rf "$AD"; mkdir -p "$AD/usr/lib" "$AD/usr/share/icons/hicolor/256x256/apps"
cp -a "$APP" "$AD/usr/lib/oncomosaic"
cp packaging/app/oncomosaic.desktop "$AD/"
cp packaging/app/icon.png "$AD/oncomosaic.png"; cp packaging/app/icon.png "$AD/usr/share/icons/hicolor/256x256/apps/oncomosaic.png"
cat > "$AD/AppRun" <<'RUN'
#!/bin/sh
HERE="$(dirname "$(readlink -f "$0")")"
# "OncoMOSAIC.AppImage cli run sheet.csv ..." runs the command-line engine; no args opens the GUI
if [ "$1" = "cli" ]; then shift; exec "$HERE/usr/lib/oncomosaic/oncomosaic-cli" "$@"; fi
exec "$HERE/usr/lib/oncomosaic/OncoMOSAIC" "$@"
RUN
chmod +x "$AD/AppRun"
curl -fsSL -o build/appimagetool https://github.com/AppImage/appimagetool/releases/download/continuous/appimagetool-x86_64.AppImage
chmod +x build/appimagetool
ARCH=x86_64 build/appimagetool --appimage-extract-and-run --comp zstd "$AD" "release/OncoMOSAIC-$VER-x86_64.AppImage"
# ---- deb ----
DB=$ROOT/build/deb; rm -rf "$DB"; mkdir -p "$DB/DEBIAN" "$DB/opt" "$DB/usr/bin" "$DB/usr/share/applications" "$DB/usr/share/icons/hicolor/256x256/apps"
cp -a "$APP" "$DB/opt/oncomosaic"
ln -s /opt/oncomosaic/oncomosaic-cli "$DB/usr/bin/oncomosaic"
ln -s /opt/oncomosaic/OncoMOSAIC "$DB/usr/bin/OncoMOSAIC"
cp packaging/app/oncomosaic.desktop "$DB/usr/share/applications/"
cp packaging/app/icon.png "$DB/usr/share/icons/hicolor/256x256/apps/oncomosaic.png"
cat > "$DB/DEBIAN/control" <<CTL
Package: oncomosaic
Version: $VER
Section: science
Priority: optional
Architecture: amd64
Maintainer: arnabmukho <91456145+arnabmukho@users.noreply.github.com>
Depends: libc6 (>= 2.28), libgl1, libegl1, libxkbcommon0, libfontconfig1, libdbus-1-3
Installed-Size: $(du -sk "$DB" | cut -f1)
Homepage: https://github.com/arnabmukho/OncoMOSAIC
Description: Unified multi-omics cancer analysis
 WES, WGS, targeted panels, total RNA-seq and Illumina 450K/EPIC methylation
 from raw data to germline/somatic variants, raw counts/TPM and beta values.
CTL
dpkg-deb --root-owner-group -Zxz --build "$DB" "release/oncomosaic_${VER}_amd64.deb"
# ---- command-line tarball for servers / HPC (no root, no desktop libraries needed) ----
CT=$ROOT/build/cli/oncomosaic-$VER; rm -rf "$ROOT/build/cli"; mkdir -p "$CT"
cp -a "$APP"/. "$CT/"; rm -f "$CT/OncoMOSAIC"
find "$CT/_internal" -maxdepth 1 -name 'PySide6' -prune -exec rm -rf {} + 2>/dev/null || true
find "$CT/_internal" -maxdepth 1 \( -name 'libQt6*' -o -name 'shiboken6' \) -exec rm -rf {} + 2>/dev/null || true
tar -C "$ROOT/build/cli" -czf "release/oncomosaic-$VER-linux-x64-cli.tar.gz" "oncomosaic-$VER"
cp packaging/hpc/install.sh release/install.sh
ls -la release
