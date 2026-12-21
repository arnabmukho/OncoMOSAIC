"""FastQC + fastp trimming (shared by DNA and RNA)."""
from __future__ import annotations

from pathlib import Path

from ..runner import Runner, Task
from ..tools import fastqc, find


def add(r: Runner, s, cfg: dict, out: Path, compress: bool = True) -> tuple[Path, Path | None]:
    """compress=False writes plain FASTQ (HISAT2's aligner binary cannot read gzip)."""
    qdir, tdir = out / "qc" / s.sample, out / "trimmed" / s.sample
    fqs = [s.fastq_1] + ([s.fastq_2] if s.fastq_2 else [])
    fdir = qdir / "fastqc"
    r.add(Task(f"fastqc_{s.sample}", [fdir], inputs=fqs,
               cmds=[lambda d=fdir: d.mkdir(parents=True, exist_ok=True),
                     fastqc(2, fdir, fqs)]))
    p = cfg["qc"]["fastp"]
    ext = ".fastq.gz" if compress else ".fastq"
    t1 = tdir / f"{s.sample}_R1{ext}"
    t2 = tdir / f"{s.sample}_R2{ext}" if s.fastq_2 else None
    cmd = [find("fastp"), "-i", s.fastq_1, "-o", t1, "-w", min(cfg["threads"], 16),
           "-q", p["qualified_quality_phred"], "-l", p["length_required"],
           "-j", qdir / "fastp.json", "-h", qdir / "fastp.html"]
    if p["cut_right"]:
        cmd += ["--cut_right", "--cut_right_mean_quality", p["cut_right_mean_quality"]]
    # Explicit adapters instead of fastp's sampling-based auto-detection, which gave different
    # answers on Linux and Windows for the same reads. -a also switches auto-detection off.
    cmd += ["-a", "AGATCGGAAGAGC", "--adapter_fasta", Path(__file__).parent.parent / "data" / "adapters.fa"]
    if t2:
        cmd += ["-I", s.fastq_2, "-O", t2]
    outs = [t1] + ([t2] if t2 else [])
    r.add(Task(f"fastp_{s.sample}", outs, inputs=fqs, cmds=[cmd], temp=outs))
    return t1, t2
