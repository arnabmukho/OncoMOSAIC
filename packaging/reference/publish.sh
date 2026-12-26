#!/usr/bin/env bash
# Package a built pack into release assets (<2 GB each) and write manifest-<pack>.json.
set -euo pipefail
PACK=${1:?pack}; OUT=${2:?outdir}; TAG=${3:?release tag}
cd "$OUT"; mkdir -p assets; A=assets
CHR=$(printf 'chr%s ' {1..22} X Y M)
if [ "$PACK" = knownsites ]; then
  # one asset per resource per chromosome => region slicing over HTTP and partial downloads
  for f in knownsites/*.vcf.gz; do
    n=$(basename "$f" .vcf.gz)
    for c in $CHR; do
      bcftools view -r "$c" -Oz -o "$A/ks.$n.$c.vcf.gz" "$f"
      bcftools index -t "$A/ks.$n.$c.vcf.gz"
    done
  done
else
  if [ "${COMPRESS:-}" = xz ]; then
    tar -cf - -C "$PACK" . | xz -T0 -6 | split -b 1900m -d -a 2 - "$A/$PACK.tar.part"
  else
    tar -cf - -C "$PACK" . | split -b 1900m -d -a 2 - "$A/$PACK.tar.part"
  fi
fi
PY=$(command -v python3 || command -v python)
"$PY" - "$PACK" "$A" > "manifest-$PACK.json" <<'PY'
import hashlib, json, os, sys
pack, d = sys.argv[1], sys.argv[2]
files = []
for n in sorted(os.listdir(d)):
    h = hashlib.sha256()
    with open(os.path.join(d, n), "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""): h.update(b)
    files.append({"name": n, "size": os.path.getsize(os.path.join(d, n)), "sha256": h.hexdigest()})
m = {"pack": pack, "kind": "vcf-per-chrom" if pack == "knownsites" else "tar-parts", "files": files}
if os.environ.get("COMPRESS") == "xz":
    m["compression"] = "xz"
print(json.dumps(m, indent=1))
PY
cp "manifest-$PACK.json" "$A/"
[ -n "${NO_UPLOAD:-}" ] && exit 0           # caller uploads after its own checks
R="--repo ${GITHUB_REPOSITORY:-arnabmukho/OncoMOSAIC}"
gh release view "$TAG" $R >/dev/null 2>&1 || gh release create "$TAG" $R --title "${TITLE:-Reference bundle: GRCh38 + GENCODE v50}" \
  --notes "${NOTES:-Reference data used by OncoMOSAIC. Installed automatically by the app on first run; no manual download needed.}" --prerelease || true   # a parallel job may have created it
gh release upload "$TAG" "$A"/* --clobber $R
