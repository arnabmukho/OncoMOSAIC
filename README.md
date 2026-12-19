# OncoMOSAIC

**Multi-Omics Somatic And Inherited Cancer analysis** — one desktop app that takes raw data to
analysis-ready results for:

| Assay | Input | Output |
|---|---|---|
| WES / WGS / targeted panel (optional BED) | FASTQ | QC, analysis-ready BAM, germline VCF, somatic VCF (Mutect2, VarScan2, consensus) |
| Total RNA-seq | FASTQ | QC, BAM, gene raw counts, TPM, FPKM (GENCODE gene IDs) |
| Illumina 450K / EPIC / EPICv2 | IDAT | sample QC, beta values, M values |

Runs natively on **Linux (AppImage, .deb)** and **Windows (.exe)** with identical tool versions and
deterministic settings, so the same input gives the same result on every machine.
Reference: **GRCh38** with the latest **GENCODE** annotation, installed once on first run.

## Samplesheet

```csv
sample,patient,type,assay,fastq_1,fastq_2,idat_prefix
P01_T,P01,tumor,WES,data/P01_T_R1.fastq.gz,data/P01_T_R2.fastq.gz,
P01_N,P01,normal,WES,data/P01_N_R1.fastq.gz,data/P01_N_R2.fastq.gz,
P01_RNA,P01,tumor,RNA,data/P01_RNA_R1.fastq.gz,data/P01_RNA_R2.fastq.gz,
P01_MET,P01,tumor,METH450K,,,idat/203456780001_R01C01
```

`type`: `tumor` | `normal`. `assay`: `WES`, `WGS`, `TARGETED`, `RNA`, `METH450K`, `METHEPIC`, `METHEPICV2`.
Tumors are paired with the normal of the same `patient` and assay; tumors without a normal run in tumor-only mode.

## Usage

```bash
oncomosaic validate samples.csv
oncomosaic run samples.csv -o results --mode germline,somatic --bed targets.bed --threads 8 --memory 16
oncomosaic run samples.csv --dry-run      # show every command without running
```

All defaults live in [`defaults.yaml`](src/oncomosaic/data/defaults.yaml); pass `-c my.yaml` to override any of them.

## Pipeline

- **QC & preprocessing:** FastQC, fastp (adapter/quality trimming)
- **DNA:** BWA-MEM → samtools fixmate/sort/markdup → GATK BQSR
  - germline: GATK HaplotypeCaller + hard filtering
  - somatic: GATK Mutect2 (gnomAD germline resource, panel of normals, contamination, orientation bias) + VarScan2; consensus of ≥2 callers
- **RNA:** HISAT2 → automatic strandedness detection → gene-level counts (htseq-count union) → TPM/FPKM, cohort matrices
- **Methylation:** minfi (Noob / Funnorm / quantile / SWAN), detection-P QC, SNP-probe removal, beta & M values

## Low-spec machines

Thread and memory limits are detected automatically; intermediates (trimmed FASTQ, unsorted BAM) are deleted as
soon as they are consumed; runs resume from the last completed step. See [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).

## License

MIT
