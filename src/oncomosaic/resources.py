"""Resource planning for low-spec machines.

Every step gets an explicit memory budget derived from the RAM actually available, so a run
never asks for more than the machine has. None of these settings change results: thread
counts, sort buffers, Java heaps and memory-mapped indexes only affect speed."""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

BWA_INDEX_GB = 5.4        # resident GRCh38 BWA index
HISAT2_INDEX_GB = 4.3     # resident GRCh38 HISAT2 index
OS_RESERVE_GB = 1.0


@dataclass
class Budget:
    ram_gb: float
    threads: int
    low_memory: bool           # less RAM than the comfortable minimum for this run
    sort_mem_mb: int           # samtools sort buffer per thread
    sort_threads: int
    java_heap_gb: int          # GATK / VarScan / Picard heap
    hisat2_mmap: bool          # memory-map the HISAT2 index instead of loading it
    align_threads: int

    def describe(self) -> str:
        return (f"{self.threads} threads, {self.ram_gb:.0f} GB RAM budget"
                f"{' (low-memory mode)' if self.low_memory else ''}; sort {self.sort_threads}x"
                f"{self.sort_mem_mb} MB, Java heap {self.java_heap_gb} GB"
                f"{', HISAT2 index memory-mapped' if self.hisat2_mmap else ''}")


def plan(cfg: dict) -> Budget:
    ram = float(cfg["max_memory_gb"])
    th = int(cfg["threads"])
    low = ram < 10
    # Alignment streams straight into sort, so the sort buffer must fit beside the index.
    free_beside_index = max(0.5, ram - BWA_INDEX_GB - OS_RESERVE_GB)
    sort_threads = max(1, min(th, 4 if low else th))
    sort_mem = int(max(128, min(2048, free_beside_index * 1024 * 0.7 / sort_threads)))
    heap = int(max(1, min(16, ram - OS_RESERVE_GB - (1 if low else 2))))
    # Each BWA thread holds roughly 250 MB of working buffers on top of the index.
    align_threads = max(1, min(th, int(max(1.0, ram - BWA_INDEX_GB - OS_RESERVE_GB) / 0.25)))
    return Budget(ram, th, low, sort_mem, sort_threads, heap,
                  hisat2_mmap=ram < HISAT2_INDEX_GB + 2.5 and os.name != "nt",   # Windows HISAT2 has no --mm
                  align_threads=align_threads)


# ---------------------------------------------------------------- disk planning
def _size_gb(paths) -> float:
    total = 0
    for p in paths:
        if p:
            p = Path(p)
            if p.is_file():
                total += p.stat().st_size
            elif p.is_dir():
                total += sum(f.stat().st_size for f in p.rglob("*") if f.is_file())
    return total / 2**30


def peak_disk_gb(sheet) -> float:
    """Worst-case scratch + results space. Samples are processed one at a time and intermediates
    are deleted as soon as they are consumed, so the peak is one sample's working set plus the
    finished outputs of all samples."""
    peak_one, kept = 0.0, 0.0
    for s in sheet.samples:
        fq = _size_gb([s.fastq_1, s.fastq_2])
        if s.assay in ("WES", "WGS", "TARGETED"):
            # trimmed fastq.gz (~1x) + sorted BAM (~1.3x) + markdup BAM (~1.3x) at the peak
            peak_one = max(peak_one, fq * 3.6)
            kept += fq * 1.3            # final recalibrated BAM
        elif s.assay == "RNA":
            peak_one = max(peak_one, fq * 5.5)   # plain trimmed FASTQ (~4x gz) + BAM
            kept += fq * 1.1
        else:
            kept += _size_gb([getattr(s, "idat", None)]) * 0.5 + 0.05
    return peak_one + kept + 2.0


def check_disk(sheet, outdir: Path) -> tuple[float, float]:
    from .config import free_space_gb
    return peak_disk_gb(sheet), free_space_gb(outdir)
