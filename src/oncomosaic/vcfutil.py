"""Small VCF helpers implemented with bundled bcftools."""
from __future__ import annotations

import subprocess
from pathlib import Path

from .tools import find


def _run(*args) -> None:
    subprocess.run([str(a) for a in args], check=True)


def merge_varscan(base: Path, final: Path) -> None:
    """Keep VarScan2 SS=2 (somatic) calls from SNV+indel VCFs, sort, merge, bgzip, index."""
    bcf = find("bcftools")
    parts = []
    for kind in ("snp", "indel"):
        src = Path(f"{base}.{kind}.vcf")
        dst = Path(f"{base}.{kind}.somatic.vcf.gz")
        _run(bcf, "view", "-i", 'INFO/SS="2"', "-Oz", "-o", dst, src)
        _run(bcf, "index", "-t", dst)
        parts.append(dst)
    tmp = Path(str(final) + ".unsorted.vcf.gz")
    _run(bcf, "concat", "-a", "-Oz", "-o", tmp, *parts)
    _run(bcf, "sort", "-Oz", "-o", final, tmp)
    _run(bcf, "index", "-t", final)
    for p in parts + [tmp]:
        p.unlink(missing_ok=True)
        Path(str(p) + ".tbi").unlink(missing_ok=True)
