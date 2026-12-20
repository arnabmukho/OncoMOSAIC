#!/usr/bin/env bash
# Build one reference pack: core | bwa | hisat2 | knownsites
# Output: <out>/<pack>/... plus <out>/<pack>.tar (uncompressed tar of already-compressed files)
set -euo pipefail
PACK=${1:?pack}; OUT=${2:?outdir}; TOOLS=${TOOLS:-}
[ -n "$TOOLS" ] && export PATH="$TOOLS/bin:$PATH"
GENCODE=50
EBI=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_$GENCODE
BROAD=https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0
SOMATIC=https://storage.googleapis.com/gatk-best-practices/somatic-hg38
CLINVAR=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
mkdir -p "$OUT/$PACK"; cd "$OUT"
get() {  # resumable download, up to 40 attempts (servers drop long TLS connections)
  local i
  for i in $(seq 40); do
    curl -fL --connect-timeout 30 --speed-time 120 --speed-limit 1024 -C - -o "$2" "$1" && return 0
    echo "retry $i for $1"; sleep $((i < 6 ? i * 5 : 30))
  done
  return 1
}
stream() { curl -fsSL --retry 10 --retry-all-errors "$1"; }
CHROMS=$(printf 'chr%s,' {1..22} X Y M); CHROMS=${CHROMS%,}

genome() {   # fetch GENCODE primary assembly as plain FASTA (shared input)
  if [ ! -f GRCh38.fa ]; then
    get $EBI/GRCh38.primary_assembly.genome.fa.gz GRCh38.fa.gz
    gzip -t GRCh38.fa.gz && gzip -dc GRCh38.fa.gz > GRCh38.fa && rm GRCh38.fa.gz
  fi
  [ -f GRCh38.fa.fai ] || samtools faidx GRCh38.fa
}

case $PACK in
core)
  genome
  d=core
  bgzip -@4 -c GRCh38.fa > $d/GRCh38.primary_assembly.genome.fa.gz
  samtools faidx $d/GRCh38.primary_assembly.genome.fa.gz
  samtools dict -a GRCh38 -s "Homo sapiens" -o $d/GRCh38.primary_assembly.genome.dict GRCh38.fa
  get $EBI/gencode.v$GENCODE.primary_assembly.annotation.gtf.gz $d/gencode.v$GENCODE.primary_assembly.annotation.gtf.gz
  get $EBI/gencode.v$GENCODE.primary_assembly.annotation.gff3.gz $d/gencode.v$GENCODE.primary_assembly.annotation.gff3.gz
  ;;
bwa)
  genome
  mkdir -p bwa/bwa
  bwa index -p bwa/bwa/GRCh38 GRCh38.fa
  ;;
hisat2)
  genome
  mkdir -p hisat2/hisat2
  hisat2-build-s -p $(nproc) GRCh38.fa hisat2/hisat2/GRCh38
  ;;
knownsites)
  genome
  d=knownsites
  for c in {1..22} X Y; do echo "$c chr$c"; done > chrmap.txt; echo "MT chrM" >> chrmap.txt
  plain()   { cat; }
  gz()      { gzip -dc; }
  # ClinVar uses 1..22/X/Y/MT without contig header lines: rename in the text stream.
  clinvar() { gzip -dc | awk 'BEGIN{OFS="\t"; while((getline l < "GRCh38.fa.fai")>0){split(l,f,"\t"); c[++n]="##contig=<ID=" f[1] ",length=" f[2] ">"}}
    /^##contig/{next} /^#CHROM/{for(i=1;i<=n;i++) print c[i]; print; next} /^#/{print; next}
    $1 ~ /^([0-9]+|X|Y|MT)$/ {$1=($1=="MT")?"chrM":"chr"$1; print}'; }
  # slim <url> <out> <pre-fn> <INFO fields to keep: "" = none>
  # Sites-only, primary chromosomes only, header rebuilt from the GENCODE FASTA index, sorted, tabix-indexed.
  slim() {
    local drop="INFO,FORMAT"
    [ -n "$4" ] && drop="^$(echo "$4" | sed 's/[^,]*/INFO\/&/g'),FORMAT"
    local src="src_$2"; get "$1" "$src"
    cat "$src" | $3 | bcftools view -G -Ou - | bcftools annotate -x "$drop" -Ou - \
      | bcftools view -t "$CHROMS" -Ou - | bcftools reheader --fai GRCh38.fa.fai - \
      | bcftools sort -m 2G -T sorttmp -Oz -o "$d/$2" -
    bcftools index -t "$d/$2"
    rm -rf sorttmp "$src"
  }
  slim $BROAD/Homo_sapiens_assembly38.dbsnp138.vcf      dbsnp138.sites.vcf.gz        plain ""
  slim $BROAD/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz mills_1000g.indels.vcf.gz gz ""
  slim $BROAD/Homo_sapiens_assembly38.known_indels.vcf.gz known_indels.vcf.gz       gz ""
  slim $SOMATIC/af-only-gnomad.hg38.vcf.gz              gnomad.af-only.vcf.gz        gz AF
  slim $SOMATIC/1000g_pon.hg38.vcf.gz                   pon_1000g.vcf.gz             gz ""
  slim $SOMATIC/small_exac_common_3.hg38.vcf.gz         exac_common_biallelic.vcf.gz gz AF
  slim $CLINVAR                                         clinvar.vcf.gz               clinvar "CLNSIG,CLNDN,CLNREVSTAT,GENEINFO"
  ;;
*) echo "unknown pack $PACK"; exit 1;;
esac
