#!/usr/bin/env bash
# Build a small real-data test set (identical bytes are then fed to every platform).
#  WES : SEQC2 HCC1395 (tumor) / HCC1395BL (normal), GRCh38 BAMs sliced to chr22 -> FASTQ
#  RNA : HCC1395 paired-end + HCC1395BL single-end, first 1M reads streamed from ENA
#  BED : chr22 GENCODE protein-coding CDS (+50 bp) intersected with SEQC2 high-confidence regions
set -euo pipefail
OUT=${1:?out}; GTF=${2:?gencode gtf.gz}; mkdir -p "$OUT"; cd "$OUT"
S=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG
# REGION / FRACTION / RNA_LINES shrink the set for the bundled example (defaults: full chr22 test)
REGION=${REGION:-chr22}; FRACTION=${FRACTION:-}; RNA_LINES=${RNA_LINES:-4000000}
for x in T N; do
  samtools view -b ${FRACTION:+-s 42${FRACTION#0}} -o wes_$x.bam "$S/data/WES/WES_EA_${x}_1.bwa.dedup.bam" "$REGION"
  samtools collate -u -O wes_$x.bam tmp_$x | samtools fastq -F 0x900 -1 WES_${x}_R1.fastq.gz -2 WES_${x}_R2.fastq.gz -0 /dev/null -s /dev/null -n -
  rm wes_$x.bam
done
curl -fsSL --retry 10 --retry-all-errors --retry-delay 5 "$S/release/latest/High-Confidence_Regions_v1.2.bed" | awk '$1=="chr22"' > hc_chr22.bed
curl -fsSL --retry 10 --retry-all-errors --retry-delay 5 "$S/release/latest/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz" -o truth_snv.vcf.gz
gzip -dc "$GTF" | awk -F'\t' '$1=="chr22" && $3=="CDS" && $9 ~ /gene_type "protein_coding"/ {s=$4-51; if(s<0)s=0; print $1"\t"s"\t"$5+50}' \
  | sort -k2,2n | awk 'BEGIN{OFS="\t"} {if(NR>1 && $2<=e){if($3>e)e=$3} else {if(NR>1)print c,s,e; c=$1;s=$2;e=$3}} END{print c,s,e}' > cds_chr22.bed
python3 - <<'PY'
def read(f): return [(l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(f) if l.strip()]
a, b = read("cds_chr22.bed"), read("hc_chr22.bed")
out, j = [], 0
for c, s, e in a:
    while j < len(b) and b[j][2] <= s: j += 1
    k = j
    while k < len(b) and b[k][1] < e:
        lo, hi = max(s, b[k][1]), min(e, b[k][2])
        if lo < hi: out.append(f"{c}\t{lo}\t{hi}\n")
        k += 1
open("targets_chr22.bed", "w").writelines(out)
PY
case "$REGION" in *:*) lo=${REGION#*:}; lo=${lo%-*}; hi=${REGION#*-}
  awk -v lo="$lo" -v hi="$hi" '$2>=lo && $3<=hi' targets_chr22.bed > t.bed && mv t.bed targets_chr22.bed;; esac
ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq
for r in 1 2; do curl -fsSL --retry 10 --retry-all-errors --retry-delay 5 "$ENA/SRR118/092/SRR11851092/SRR11851092_$r.fastq.gz" | gzip -dc | head -n "$RNA_LINES" | gzip -1 > RNA_T_R$r.fastq.gz || true; done
curl -fsSL --retry 10 --retry-all-errors --retry-delay 5 "$ENA/SRR913/002/SRR9134432/SRR9134432.fastq.gz" | gzip -dc | head -n "$RNA_LINES" | gzip -1 > RNA_N_R1.fastq.gz || true
cat > samplesheet.csv <<CSV
sample,patient,type,assay,fastq_1,fastq_2,idat_prefix
HCC1395_WES,HCC1395,tumor,WES,WES_T_R1.fastq.gz,WES_T_R2.fastq.gz,
HCC1395BL_WES,HCC1395,normal,WES,WES_N_R1.fastq.gz,WES_N_R2.fastq.gz,
HCC1395_RNA,HCC1395,tumor,RNA,RNA_T_R1.fastq.gz,RNA_T_R2.fastq.gz,
HCC1395BL_RNA,HCC1395,normal,RNA,RNA_N_R1.fastq.gz,,
CSV
ls -la
