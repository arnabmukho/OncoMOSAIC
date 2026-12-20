#!/usr/bin/env bash
# Run each bundled tool on a tiny dataset; print checksums so Linux/Windows outputs can be compared.
set -euo pipefail
T="$(cd "$1" && pwd)"; B="$T/bin"; X=$([ -f "$B/bwa.exe" ] && echo .exe || echo)
export PATH="$B:$PATH"
D=$(mktemp -d); cd "$D"
python3 - <<'PY'
import random
random.seed(1)
g="".join(random.choice("ACGT") for _ in range(20000))
open("ref.fa","w").write(">chrT\n"+"\n".join(g[i:i+60] for i in range(0,len(g),60))+"\n")
def rc(s): return s[::-1].translate(str.maketrans("ACGT","TGCA"))
with open("r1.fq","w") as a, open("r2.fq","w") as b:
    for i in range(2000):
        p=random.randint(0,19500); f=g[p:p+100]; r=rc(g[p+300-100:p+300]) if p+300<=20000 else rc(g[-100:])
        if i%10==0: f=f[:50]+("A" if f[50]!="A" else "C")+f[51:]
        a.write(f"@r{i}/1\n{f}\n+\n{'I'*100}\n"); b.write(f"@r{i}/2\n{r}\n+\n{'I'*100}\n")
PY
fastp$X -i r1.fq -I r2.fq -o t1.fq -O t2.fq -w 2 -j fp.json -h fp.html 2>/dev/null
bwa$X index ref.fa 2>/dev/null
bwa$X mem -t 2 -K 100000000 -R '@RG\tID:s\tSM:s' ref.fa t1.fq t2.fq 2>/dev/null > a.sam
samtools$X sort -@2 -o a.bam a.sam && samtools$X index a.bam
samtools$X view a.bam | cut -f1-9 | md5sum | cut -d' ' -f1 | tee -a "${CHECKSUMS:-/dev/null}" | sed 's/^/bwa_alignments  /'
bcftools$X mpileup -f ref.fa a.bam 2>/dev/null | bcftools$X call -mv 2>/dev/null | grep -v '^##' | md5sum | cut -d' ' -f1 | tee -a "${CHECKSUMS:-/dev/null}" | sed 's/^/bcftools_calls  /'
hisat2-build-s$X -q ref.fa hs
hisat2-align-s$X -p 2 --reorder -x hs -1 t1.fq -2 t2.fq --no-unal 2>/dev/null | grep -v '^@' | cut -f1-9 | md5sum | cut -d' ' -f1 | tee -a "${CHECKSUMS:-/dev/null}" | sed 's/^/hisat2_alignments  /'
printf 'chrT\tS\tgene\t1\t9000\t.\t+\t.\tgene_id "G1";\nchrT\tS\texon\t1\t9000\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\nchrT\tS\tgene\t10001\t19000\t.\t-\t.\tgene_id "G2";\nchrT\tS\texon\t10001\t19000\t.\t-\t.\tgene_id "G2"; transcript_id "T2";\n' > g.gtf
featureCounts$X -a g.gtf -p --countReadPairs -T 2 -o fc.txt a.bam >/dev/null 2>&1
grep -v '^#' fc.txt | cut -f1,6,7 | md5sum | cut -d' ' -f1 | tee -a "${CHECKSUMS:-/dev/null}" | sed 's/^/featurecounts  /'
"$T/jre/bin/java$X" -version 2>&1 | head -1
"$T/jre/bin/java$X" -jar "$T/share/gatk-package-local.jar" --version 2>&1 | grep -i 'version' | head -1
mkdir -p fqc
if [ -n "$X" ]; then TW=$(cygpath -w "$T"); CP="$TW\\share\\FastQC;$TW\\share\\FastQC\\*"; else CP="$T/share/FastQC:$T/share/FastQC/*"; fi
"$T/jre/bin/java$X" -Djava.awt.headless=true -Dfastqc.output_dir=fqc -cp "$CP" uk.ac.babraham.FastQC.FastQCApplication r1.fq >/dev/null 2>&1
test -f fqc/r1_fastqc.html && echo "fastqc ok"
export CURL_CA_BUNDLE="$T/share/cacert.pem"
n=$(tabix$X https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz 17:43044295-43050000 | wc -l)
[ "$n" -gt 10 ] && echo "remote range query ok ($n records)"
echo SMOKE_OK
