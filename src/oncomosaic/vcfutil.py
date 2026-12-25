"""Small VCF helpers implemented with bundled bcftools."""
from __future__ import annotations

import subprocess
from pathlib import Path

from .tools import find, sort_tmp


def _run(*args) -> None:
    subprocess.run([str(a) for a in args], check=True)


def _ss_expr(vcf: Path) -> str:
    """VarScan declares SS as String in some builds and Integer in others."""
    with open(vcf, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("##"):
                break
            if line.startswith("##INFO=<ID=SS,") and "Type=String" not in line:
                return "INFO/SS==2"
    return 'INFO/SS="2"'


def merge_varscan(base: Path, final: Path) -> None:
    """Keep VarScan2 SS=2 (somatic) calls from SNV+indel VCFs, sort, merge, bgzip, index."""
    bcf = find("bcftools")
    parts = []
    for kind in ("snp", "indel"):
        src = Path(f"{base}.{kind}.vcf")
        dst = Path(f"{base}.{kind}.somatic.vcf.gz")
        _run(bcf, "view", "-i", _ss_expr(src), "-Oz", "-o", dst, src)
        _run(bcf, "index", "-t", dst)
        parts.append(dst)
    tmp = Path(str(final) + ".unsorted.vcf.gz")
    _run(bcf, "concat", "-a", "-Oz", "-o", tmp, *parts)
    _run(bcf, "sort", "-T", sort_tmp(), "-Oz", "-o", final, tmp)
    _run(bcf, "index", "-t", final)
    for p in parts + [tmp]:
        p.unlink(missing_ok=True)
        Path(str(p) + ".tbi").unlink(missing_ok=True)
