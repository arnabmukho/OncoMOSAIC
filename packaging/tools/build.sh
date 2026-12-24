#!/usr/bin/env bash
# Build pinned native tools from source. Runs on Linux and on Windows (MSYS2 UCRT64) identically.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/versions.env"
OUT="${1:?output dir}"; mkdir -p "$OUT/bin" "$OUT/share"; OUT="$(cd "$OUT" && pwd)"
WORK="${WORK:-$PWD/_build}"; mkdir -p "$WORK"; cd "$WORK"
J=$(nproc)
case "$(uname -s)" in MINGW*|MSYS*) WIN=1; EXE=.exe ;; *) WIN=0; EXE= ;; esac
apply_patch() { local p="$HERE/patches/$2-mingw.patch"; if [ $WIN = 1 ] && [ -f "$p" ]; then (cd "$1" && patch -p1 < "$p"); fi; }
fetch() { [ -f "$2" ] || curl -fsSL --retry 3 -o "$2" "$1"; }

# Static compression libraries (libdeflate, ISA-L) built from source on Linux so the binaries do not
# depend on distribution packages; MSYS2 provides the same versions on Windows.
DEPS="$WORK/deps"
if [ $WIN = 0 ] && [ ! -f "$DEPS/lib/libisal.a" ]; then
  fetch https://github.com/ebiggers/libdeflate/archive/refs/tags/v1.22.tar.gz libdeflate.tgz
  tar xzf libdeflate.tgz && cmake -S libdeflate-1.22 -B libdeflate-build -DCMAKE_BUILD_TYPE=Release \
    -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_INSTALL_PREFIX="$DEPS" \
    -DCMAKE_INSTALL_LIBDIR=lib && cmake --build libdeflate-build -j$J && cmake --install libdeflate-build
  fetch https://github.com/intel/isa-l/archive/refs/tags/v2.31.0.tar.gz isal.tgz
  tar xzf isal.tgz && (cd isa-l-2.31.0 && ./autogen.sh && ./configure --prefix="$DEPS" --libdir="$DEPS/lib" \
    --disable-shared --with-pic && make -j$J && make install)
fi
if [ $WIN = 0 ]; then export CPPFLAGS="-I$DEPS/include ${CPPFLAGS:-}" LDFLAGS="-L$DEPS/lib ${LDFLAGS:-}"; fi

# htslib / samtools / bcftools (static htslib inside each tool)
for t in htslib:$HTSLIB samtools:$SAMTOOLS bcftools:$BCFTOOLS; do
  n=${t%%:*}; v=${t##*:}
  fetch "https://github.com/samtools/$n/releases/download/$v/$n-$v.tar.bz2" "$n-$v.tar.bz2"
  [ -d "$n-$v" ] || tar xjf "$n-$v.tar.bz2"
done
(cd htslib-$HTSLIB && ./configure --enable-libcurl --disable-gcs --disable-s3 --disable-plugins && make -j$J lib-static bgzip tabix)
(cd samtools-$SAMTOOLS && ./configure --with-htslib=../htslib-$HTSLIB --without-curses && make -j$J && cp samtools$EXE "$OUT/bin/")
(cd bcftools-$BCFTOOLS && ./configure --with-htslib=../htslib-$HTSLIB --disable-libgsl && make -j$J && cp bcftools$EXE "$OUT/bin/")
cp htslib-$HTSLIB/bgzip$EXE htslib-$HTSLIB/tabix$EXE "$OUT/bin/"

# bwa
fetch "https://github.com/lh3/bwa/archive/refs/tags/v$BWA.tar.gz" "bwa-$BWA.tar.gz"
[ -d "bwa-$BWA" ] || { tar xzf "bwa-$BWA.tar.gz"; apply_patch bwa-$BWA bwa; }
if [ $WIN = 1 ]; then
  cp -r "$HERE/compat" bwa-$BWA/
  # Windows 'long' is 32-bit: the GRCh38 .bwt (>2 GB) needs 64-bit file offsets.
  sed -i 's/^int err_fseek(FILE \*stream, long offset, int whence)/int err_fseek(FILE *stream, int64_t offset, int whence)/;
          s/int ret = fseek(stream, offset, whence);/int ret = _fseeki64(stream, offset, whence);/;
          s/^long err_ftell(FILE \*stream)/int64_t err_ftell(FILE *stream)/;
          s/long ret = ftell(stream);/int64_t ret = _ftelli64(stream);/' bwa-$BWA/utils.c
  sed -i 's/int err_fseek(FILE \*stream, long offset, int whence)/int err_fseek(FILE *stream, int64_t offset, int whence)/;
          s/long err_ftell(FILE \*stream)/int64_t err_ftell(FILE *stream)/' bwa-$BWA/utils.h
  grep -q '_ftelli64' bwa-$BWA/utils.c && grep -q 'int64_t err_ftell' bwa-$BWA/utils.h || { echo "bwa 64-bit offset patch failed"; exit 1; }
  (cd bwa-$BWA && gcc -O2 -c compat/compat.c -o compat/compat.o -Icompat && \
   make -k -j$J CFLAGS="-g -O2 -Wno-unused-function -Icompat -include compat/compat.h" \
        LIBS="compat/compat.o -lm -lz -lpthread -lpsapi" && cp bwa$EXE "$OUT/bin/")
else
  (cd bwa-$BWA && make -j$J CFLAGS="-g -O2 -Wall -Wno-unused-function" && cp bwa$EXE "$OUT/bin/")
fi

# fastp (needs isa-l + libdeflate from system packages)
fetch "https://github.com/OpenGene/fastp/archive/refs/tags/v$FASTP.tar.gz" "fastp-$FASTP.tar.gz"
[ -d "fastp-$FASTP" ] || tar xzf "fastp-$FASTP.tar.gz"
if [ $WIN = 0 ]; then
  (cd fastp-$FASTP && make -j$J INCLUDE_DIRS="$DEPS/include" LIBRARY_DIRS="$DEPS/lib" \
     LD_FLAGS="-L$DEPS/lib -l:libisal.a -l:libdeflate.a -lpthread -static-libstdc++ -static-libgcc" && cp fastp$EXE "$OUT/bin/")
else
  (cd fastp-$FASTP && make -j$J && cp fastp$EXE "$OUT/bin/")
fi

# hisat2
fetch "https://github.com/DaehwanKimLab/hisat2/archive/refs/tags/v$HISAT2.tar.gz" "hisat2-$HISAT2.tar.gz"
[ -d "hisat2-$HISAT2" ] || { tar xzf "hisat2-$HISAT2.tar.gz" --exclude="hisat2-$HISAT2/evaluation" --exclude="*.py"; apply_patch hisat2-$HISAT2 hisat2; }
(cd hisat2-$HISAT2 && make -k -j$J hisat2-align-s hisat2-build-s && cp hisat2-align-s$EXE hisat2-build-s$EXE "$OUT/bin/")

# featureCounts (Subread)
fetch "https://sourceforge.net/projects/subread/files/subread-$SUBREAD/subread-$SUBREAD-source.tar.gz/download" "subread-$SUBREAD.tar.gz"
[ -d "subread-$SUBREAD-source" ] || tar xzf "subread-$SUBREAD.tar.gz"
if [ $WIN = 1 ]; then
  cp -r "$HERE/compat" subread-$SUBREAD-source/src/
  gcc -O2 -c "$HERE/compat/compat.c" -o subread-$SUBREAD-source/src/compat/compat.o -I"$HERE/compat"
  (cd subread-$SUBREAD-source/src && make -k -j$J -f Makefile.Linux featureCounts \
     CC_EXEC="gcc -Icompat -include compat/compat.h" \
     LDFLAGS="-pthread -lz -lm -O3 -DMAKE_FOR_EXON -D MAKE_STANDALONE compat/compat.o -lpsapi -lws2_32 -liphlpapi")
else
  (cd subread-$SUBREAD-source/src && make -j$J -f Makefile.Linux featureCounts)
fi
cp subread-$SUBREAD-source/src/featureCounts$EXE "$OUT/bin/" 2>/dev/null || cp subread-$SUBREAD-source/bin/featureCounts$EXE "$OUT/bin/"

# Java tools (platform-independent jars)
fetch "https://github.com/broadinstitute/gatk/releases/download/$GATK/gatk-$GATK.zip" gatk.zip
unzip -oq gatk.zip && cp gatk-$GATK/gatk-package-$GATK-local.jar "$OUT/share/gatk-package-local.jar"
fetch "https://github.com/dkoboldt/varscan/raw/master/VarScan.v$VARSCAN.jar" "$OUT/share/VarScan.jar"
fetch "https://www.bioinformatics.babraham.ac.uk/projects/fastqc/fastqc_v$FASTQC.zip" fastqc.zip
unzip -oq fastqc.zip && rm -rf "$OUT/share/FastQC" && cp -r FastQC "$OUT/share/FastQC"

# Pinned Java runtime (Temurin)
os=$([ $WIN = 1 ] && echo windows || echo linux); ext=$([ $WIN = 1 ] && echo zip || echo tar.gz)
# Temurin's GitHub release files are permanent; the api.adoptium.net redirector started refusing CI (403).
jv=$(printf '%s' "$JRE" | sed 's/%2B/+/'); jmaj=${jv%%.*}
fetch "https://github.com/adoptium/temurin${jmaj}-binaries/releases/download/jdk-${jv/+/%2B}/OpenJDK${jmaj}U-jre_x64_${os}_hotspot_${jv/+/_}.$ext" "jre.$ext"
rm -rf "$OUT/jre" jre_x && mkdir jre_x
if [ $WIN = 1 ]; then unzip -q jre.zip -d jre_x; else tar xzf jre.tar.gz -C jre_x; fi
mv jre_x/* "$OUT/jre"

# Bundle runtime DLLs on Windows so the exes run without MSYS2
if [ $WIN = 1 ]; then
  for f in "$OUT"/bin/*.exe; do
    ldd "$f" | awk '$3 ~ /\.dll$/ && tolower($3) !~ /\/c\/windows/ {print $3}'
  done | sort -u | xargs -r -I{} cp {} "$OUT/bin/"
  cp htslib-$HTSLIB/hts-*.dll "$OUT/bin/" 2>/dev/null || true
fi
# CA bundle for HTTPS range requests (remote region slicing of reference VCFs)
fetch https://curl.se/ca/cacert.pem "$OUT/share/cacert.pem"
cp "$HERE/versions.env" "$OUT/VERSIONS"
echo "built tools in $OUT"; ls -la "$OUT/bin"
