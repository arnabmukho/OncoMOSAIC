# System requirements

OncoMOSAIC runs natively on 64-bit **Windows** and **Linux** (x86-64). macOS and ARM processors are not supported yet.

## Operating systems

| Platform | Supported versions | Tested in CI on every release |
|---|---|---|
| Windows | Windows 10 (21H2 or newer), Windows 11, Windows Server 2019/2022/2025 | Windows Server 2022, 2025 |
| Linux: AppImage | any x86-64 distribution with glibc ≥ 2.28 (2018 or newer) | Ubuntu 20.04/22.04/24.04, Debian 11/12, Linux Mint 21, Fedora 41, Rocky Linux 8/9, AlmaLinux 9, openSUSE Leap 15.6, Arch Linux |
| Linux: .deb | Debian 11+, Ubuntu 20.04+, Linux Mint 20+ and derivatives | Ubuntu, Debian, Mint |

The desktop window needs a graphical session with OpenGL, which is standard on desktop installs. On headless
servers use the command line (`oncomosaic run …`), which needs no graphics libraries.

## Hardware

| Analysis | Minimum | Recommended |
|---|---|---|
| **Methylation arrays only** (450K/EPIC) | 2 cores, 4 GB RAM, 5 GB free disk | 4 cores, 16 GB RAM (cohorts > 200 arrays) |
| **Targeted panel / WES** (tumor + normal) | 4 cores, 8 GB RAM, 60 GB free disk | 8–16 cores, 32 GB RAM, 250 GB SSD |
| **Total RNA-seq** | 4 cores, 8 GB RAM, 60 GB free disk | 8–16 cores, 32 GB RAM, 250 GB SSD |
| **WGS 30×** (tumor + normal) | 8 cores, 16 GB RAM, 700 GB free disk | 16–32 cores, 64 GB RAM, 1.5 TB NVMe SSD |

Where the numbers come from:

- **RAM:** the BWA-MEM GRCh38 index needs about 5.5 GB resident and the HISAT2 index about 4.5 GB. GATK is capped
  at your memory setting (maximum 16 GB) and samtools sort memory scales with it. 8 GB therefore runs every step, but slowly.
- **Disk:** about 10 GB of reference packs (core + BWA + HISAT2), plus input FASTQ, plus roughly 1.5–2× the input size
  for the largest intermediate. Intermediates are deleted as soon as they are consumed. A WGS run adds about 5 GB of
  known-sites data; BED runs fetch only the target regions.
- **CPU:** any x86-64 processor from about 2010 onward (SSE4.1). More cores shorten alignment and calling almost linearly.
  Results are identical whatever the thread count.

## Typical run times (8 cores, 32 GB RAM, SSD)

| Data | Approximate time |
|---|---|
| Methylation, 24 EPIC arrays | 5–10 min |
| RNA-seq, 30 M read pairs | 40–60 min per sample |
| WES 100×, tumor + normal | 3–5 h per pair |
| WGS 30×, tumor + normal | 30–48 h per pair |

## Network

- **First run:** reference packs are downloaded from GitHub Releases, about 1–10 GB depending on assays. Downloads resume
  after interruption and are verified by SHA-256.
- **Exome and panel runs with a BED file** fetch known-site data for the target regions only, a few MB to tens of MB.
- **Afterwards:** fully offline. The only exception is the optional MyVariant.info annotation.

## Checking a computer

```bash
oncomosaic check            # Linux .deb, or: ./OncoMOSAIC-*.AppImage cli check
oncomosaic-cli.exe check    # Windows
```

This reports cores, RAM and free disk against the minimums above and starts every bundled tool
(samtools, bcftools, bwa, fastp, HISAT2, featureCounts, Java/GATK, R/minfi).
