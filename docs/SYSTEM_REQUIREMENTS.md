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
| **Total RNA-seq** | 2 cores, 4 GB RAM, 15 GB + 2.5× FASTQ size free | 8 cores, 16 GB RAM, SSD |
| **Targeted panel / WES** (tumor + normal) | 2 cores, 8 GB RAM, 15 GB + 3.6× largest FASTQ pair + 1.3× each sample | 8 cores, 16 GB RAM, SSD |
| **WGS 30×** (tumor + normal) | 4 cores, 8 GB RAM, about 400 GB free disk | 16–32 cores, 32–64 GB RAM, 1 TB NVMe SSD |

## How OncoMOSAIC fits on small machines

None of the measures below change results. They only change speed, and the parity tests check that.

- **Every step gets a memory budget.** Before a run, OncoMOSAIC plans memory from the RAM actually free:
  - samtools sort buffers and thread counts;
  - the Java heap for GATK and VarScan2;
  - the number of BWA threads, so working buffers fit beside the 5.4 GB index.

  The plan is printed at the start of every run (`resources: ...` in the log).
- **Alignment never writes SAM.** BWA-MEM streams into `samtools fixmate` and `sort`, and HISAT2 streams into `sort`.
  For 30× WGS this removes a temporary file of more than 300 GB per sample.
- **Low-RAM RNA-seq.** Under about 7 GB of RAM, HISAT2 memory-maps its index (`--mm`) instead of loading it, so
  RNA-seq runs on 4 GB machines.
- **DNA on less than 7 GB.** The run still proceeds with a warning, but the operating system pages the BWA index
  to disk and alignment becomes several times slower.
- **Intermediates are deleted the moment their last consumer finishes:**
  - trimmed FASTQ, after alignment;
  - sorted BAM, after duplicate marking;
  - duplicate-marked BAM, after recalibration.

  Samples are processed one at a time, so peak disk use is one sample's working set plus the finished outputs.
- **Disk check before anything runs.** Peak disk use is estimated from your actual FASTQ sizes. If the results
  folder is too small, the run stops before it starts rather than failing hours in. Override this with
  `--ignore-disk-check`.
- **Small reference downloads.** BED-targeted runs fetch only the known-site regions they need, typically tens of
  MB. Methylation needs no genome download.
- **Results are identical on any machine.** Thread counts, buffers and memory-mapping do not change them.
- **CPU:** any x86-64 processor from about 2010 onward (SSE4.1). More cores shorten alignment and calling almost
  linearly.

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
