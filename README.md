<p align="center"><img src="packaging/app/icon-512.png" width="128" alt=""></p>

# OncoMOSAIC

**Multi-Omics Somatic And Inherited Cancer analysis.** One desktop app that takes raw data to analysis-ready results,
with identical results on Linux and Windows.

| Assay | Input | Output |
|---|---|---|
| WES / WGS / targeted panel (optional BED) | FASTQ | QC reports, analysis-ready BAM, germline VCF (HaplotypeCaller, DeepVariant, Strelka2), somatic VCF (Mutect2, VarScan2, Strelka2, consensus), VEP or bcftools-csq annotation, MAF, oncoplot, lollipops, Ti/Tv, VAF, TMB, TCGA comparison |
| Total RNA-seq (paired or single end) | FASTQ | QC, BAM (HISAT2 or STAR), gene raw counts, TPM, FPKM, cohort matrices, differential expression (DESeq2, edgeR, limma-voom) with volcano, MA, PCA and heatmaps |
| Illumina 450K / EPIC / EPICv2 | IDAT | sample QC, beta values, M values (GRCh38 probe coordinates) |

Reference: **GRCh38** (GENCODE primary assembly) with **GENCODE v50** annotation only.

Every run ends with an HTML report, and the app's **Results** page opens every output in place: plots,
DEG and mutation tables, MAF, VCF, FASTQ reads, BAM regions (coverage and reads), reports and the exact
commands of each step.

<p align="center"><img src="docs/screenshots/samples.png" width="49%" alt="Samples"> <img src="docs/screenshots/analysis.png" width="49%" alt="Analysis options"></p>
<p align="center"><img src="docs/screenshots/run.png" width="49%" alt="Live pipeline map"> <img src="docs/screenshots/reference.png" width="49%" alt="Reference data"></p>
<p align="center"><img src="docs/screenshots/results_mutations.png" width="49%" alt="Results: oncoplot"> <img src="docs/screenshots/results_deg.png" width="49%" alt="Results: DEG volcano"></p>

## Install

Download from [Releases](https://github.com/arnabmukho/OncoMOSAIC/releases):

| Platform | File |
|---|---|
| Windows 10/11 (64-bit) | `OncoMOSAIC-<version>-windows-x64-setup.exe` |
| Linux (any distro, glibc ≥ 2.28) | `OncoMOSAIC-<version>-x86_64.AppImage` (`chmod +x`, then run) |
| Debian / Ubuntu | `oncomosaic_<version>_amd64.deb` (`sudo apt install ./oncomosaic_*.deb`) |

Every tool runs natively on each platform; nothing else needs to be installed: no Java, R, Python, conda, Docker or WSL.

## System requirements

| | Minimum | Recommended |
|---|---|---|
| Methylation arrays | 2 cores · 4 GB RAM · 5 GB disk | 4 cores · 16 GB RAM |
| RNA-seq | 2 cores · 4 GB RAM · 15 GB + 2.5× FASTQ | 8 cores · 16 GB RAM · SSD |
| Panel / WES | 2 cores · 8 GB RAM · ~60 GB disk | 8 cores · 16 GB RAM · SSD |
| WGS 30× tumor/normal | 4 cores · 8 GB RAM · ~400 GB disk | 16–32 cores · 32–64 GB RAM · 1 TB NVMe |

Supported on Windows 10/11 and Server 2019+, and on any x86-64 Linux with glibc ≥ 2.28 (Ubuntu 20.04+, Debian 11+,
RHEL/Rocky/Alma 8+, Fedora, openSUSE, Mint, Arch). Each release is tested on all of these.
Details and run times are in [docs/SYSTEM_REQUIREMENTS.md](docs/SYSTEM_REQUIREMENTS.md). Run `oncomosaic check` to test a computer.

## Reference data, installed automatically

The app downloads only what your samplesheet needs, once, with resume, retries and SHA-256 verification:

| Pack | Needed for | Size (approx.) |
|---|---|---|
| core (genome, GENCODE GTF/GFF3) | DNA, RNA | ~1 GB |
| bwa index | DNA | ~5 GB |
| hisat2 index | RNA | ~4 GB |
| known sites (dbSNP, Mills, known indels, gnomAD AF, panel of normals, ClinVar) | WGS | ~5 GB |

With a **BED file** (WES/targeted), known sites are **not** downloaded in full. Only the target regions are fetched
over HTTP range requests, typically a few tens of MB. Methylation arrays need no download.

### Where files are written

Nothing large goes to the system drive unless you choose it:

| What | Where |
|---|---|
| Results, logs, intermediate files | the results folder you choose |
| Temporary files (Java, R, samtools, bcftools, GATK, Linux tools) | `<results>/tmp` (or `--tmp`, e.g. node-local scratch) |
| Reference packs, analysis engines, Linux tools | the **data folder**: by default on the **same drive as the results** (`<drive>\OncoMOSAIC_data`); set it once in the app (Reference page) or with `oncomosaic setup --data-dir D:\OncoMOSAIC_data`, or per run with `--data-dir` |

On HPC, point `ONCOMOSAIC_HOME` at a shared project folder so a whole lab uses one copy.

## Samplesheet

```csv
sample,patient,type,assay,fastq_1,fastq_2,idat_prefix
P01_T,P01,tumor,WES,data/P01_T_R1.fastq.gz,data/P01_T_R2.fastq.gz,
P01_N,P01,normal,WES,data/P01_N_R1.fastq.gz,data/P01_N_R2.fastq.gz,
P01_RNA,P01,tumor,RNA,data/P01_RNA_R1.fastq.gz,data/P01_RNA_R2.fastq.gz,
P01_MET,P01,tumor,METHEPIC,,,idat/206467010001_R01C01
```

- `type`: `tumor` | `normal`
- `assay`: `WES`, `WGS`, `TARGETED`, `RNA`, `METH450K`, `METHEPIC`, `METHEPICV2`
- Tumors pair with the normal of the same `patient` and assay. Tumors without a normal run in tumor-only mode.
- Relative paths are resolved from the samplesheet's folder. `idat_prefix` is the path without `_Grn.idat`/`_Red.idat`.

## Use

**GUI:** open OncoMOSAIC, load or build the samplesheet, choose options, then click **Run**. Runs resume from the last completed step.

**Command line:**

```bash
oncomosaic validate samples.csv
oncomosaic run samples.csv -o results --mode germline,somatic --bed targets.bed --threads 8 --memory 16
oncomosaic run samples.csv --dry-run          # print every command, run nothing
oncomosaic reference --packs core,bwa         # pre-install reference packs
```

On Linux the AppImage runs the CLI with `./OncoMOSAIC-*.AppImage cli run ...`. On Windows the CLI is `oncomosaic-cli.exe`.
All parameters are in [`defaults.yaml`](src/oncomosaic/data/defaults.yaml) and can be overridden with `-c my.yaml`.

## Command line and HPC clusters

Install on any Linux server without root (no desktop libraries needed):

```bash
curl -fsSL https://github.com/arnabmukho/OncoMOSAIC/releases/latest/download/install.sh | bash
# shared lab copy of the reference and engines:
#   bash install.sh --data /project/shared/oncomosaic && oncomosaic setup --all
```

```bash
oncomosaic examples          # example commands for every analysis
oncomosaic options           # every option with its default (change with --set key=value or -c file.yaml)
oncomosaic run samples.csv -o results --mode somatic,germline --bed kit.bed --threads 32 --memory 64
oncomosaic run rna.csv -o results --deg-methods deseq2,edger,limma --fdr 0.05 --lfc 1
oncomosaic run meth.csv -o results --normalization funnorm
oncomosaic submit samples.csv -o results --scheduler slurm --partition compute --time 24:00:00 --threads 32 --memory 64
```

`submit` writes a SLURM, PBS or SGE job script into the results folder and submits it (`--print` only
writes it). Re-running the same command resumes; finished steps are skipped. `--tmp /scratch/...` puts
temporary files on node-local disk. The desktop installers include the same `oncomosaic` command.

## Methods

| Step | Tools (pinned versions, identical on all platforms) |
|---|---|
| QC / trimming | FastQC 0.12.1, fastp 0.24.0 |
| DNA alignment | BWA-MEM 0.7.18 (`-K` fixed), samtools 1.21 fixmate/sort/markdup, GATK 4.6.1.0 BQSR |
| Germline | GATK HaplotypeCaller with SNP/indel hard filters (QD, FS, MQ, SOR, MQRankSum, ReadPosRankSum); optional DeepVariant 1.6.1 (Google's official build, packaged to run without Docker; downloaded only when selected) and Strelka2 2.9.10 |
| Somatic | GATK Mutect2 with gnomAD germline resource, panel of normals, contamination and read-orientation models, FilterMutectCalls; VarScan2 2.4.6; optional Strelka2 2.9.10; consensus of ≥2 callers |
| Annotation | bcftools 1.21 `csq` (built in) or Ensembl VEP 113 with the GENCODE v50 GFF3 (no 25 GB cache); ClinVar, gnomAD AF; optional MyVariant.info (rsID, CADD, COSMIC) |
| Mutations | MAF (GDC column layout) per tumor and per cohort; maftools: oncoplot, MAF summary, Ti/Tv, lollipops, VAF, somatic interactions, TMB, TCGA comparison, oncogenic pathways, drug–gene interactions |
| RNA | HISAT2 2.2.1 (`--reorder`) or STAR 2.7.11b two-pass, automatic strandedness detection, featureCounts 2.0.8, TPM/FPKM from union-exon gene length |
| Differential expression | DESeq2, edgeR (quasi-likelihood; exact test with fixed BCV when a group has one sample), limma-voom; groups from the samplesheet `condition` column, else tumor vs normal |
| Methylation | R 4.4.2 / Bioconductor 3.20 minfi (Noob, Funnorm, quantile, SWAN), detection-P QC, GRCh38 Infinium manifests and probe masks |

Strelka2, STAR and VEP are Linux programs. On Linux they run natively; on Windows the same binaries run
through WSL2, so results match. They download once, only when selected, into the data folder.

On Windows OncoMOSAIC **uses the WSL Linux you already have** (Ubuntu, Debian, ...): it only unpacks the
tools into the data folder and runs them from there; nothing is installed inside your distribution and
Docker's helper distributions are never used. Only if WSL2 is on but no distribution exists does it
import a small private image, with its disk file in the data folder. If WSL2 is off, Windows asks once
for administrator rights (and may need a restart) the first time you select one of these tools, press
**Set up WSL2 for Linux tools**, or run `oncomosaic-cli setup --wsl`. The installer option is unticked by
default and silent installs never change Windows features. To pick a specific distribution, set
`ONCOMOSAIC_WSL_DISTRO=<name>`.

## Low-spec machines

- Threads and memory are detected automatically and can be capped.
- Intermediate files (trimmed FASTQ, SAM, unsorted and duplicate-marked BAM) are deleted as soon as they are consumed.
- Only the reference packs a run needs are downloaded, and only target regions for BED runs.
- A disk-space check runs before every run, and runs resume after interruption.

## Reproducibility

See [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md). Each build compiles every native tool from source on Linux and
Windows, runs both on the same data, and fails if any output differs.

## License

MIT. Third-party tools are distributed under their own licenses.
