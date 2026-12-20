"""`oncomosaic check`: verify every bundled tool starts on this computer and report resources."""
from __future__ import annotations

import os
import platform
import shutil
import subprocess
from pathlib import Path

import psutil

from .tools import bundle_dir, find, java_jar, rscript

MIN = {"cores": 2, "ram_gb": 4, "disk_gb": 15}


def _try(cmd: list, expect: str | None = None) -> tuple[bool, str]:
    try:
        r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, timeout=120)
        out = (r.stdout + r.stderr).strip().splitlines()
        ok = (expect in (r.stdout + r.stderr)) if expect else r.returncode == 0
        if not ok:   # show the whole error so problems can be diagnosed from a single run
            return ok, "\n      ".join(out[-25:])
        return ok, (out[0] if out else "")[:70]
    except Exception as e:  # noqa: BLE001
        return False, str(e)[:70]


def run_checks() -> int:
    print(f"OncoMOSAIC self-check on {platform.system()} {platform.release()} ({platform.machine()})")
    cores = psutil.cpu_count(logical=False) or os.cpu_count() or 1
    ram = psutil.virtual_memory().total / 2**30
    disk = shutil.disk_usage(Path.home()).free / 2**30
    print(f"  CPU cores {cores} · RAM {ram:.0f} GB · free disk {disk:.0f} GB")
    for k, have in (("cores", cores), ("ram_gb", ram), ("disk_gb", disk)):
        if have < MIN[k]:
            print(f"  ! below minimum {k.replace('_gb', '')}: {have:.0f} < {MIN[k]}")
    checks = [
        ("samtools", [find("samtools"), "--version"], "samtools"),
        ("bcftools", [find("bcftools"), "--version"], "bcftools"),
        ("tabix", [find("tabix"), "--version"], "tabix"),
        ("bwa", [find("bwa")], "Usage"),
        ("fastp", [find("fastp"), "--version"], "fastp"),
        ("hisat2", [find("hisat2"), "--version"], "version"),
        ("featureCounts", [find("featureCounts"), "-v"], "featureCounts"),
    ]
    from . import runtime
    if runtime.present("java"):
        checks += [("java", [find("java"), "-version"], "version"),
                   ("GATK", [*java_jar("gatk-package-local.jar"), "--version"], "Version")]
    else:
        print(f"  --  {'java + GATK':14s} not downloaded yet (fetched automatically on first DNA/RNA run, "
              f"or now with 'oncomosaic setup')")
    failed = 0
    for name, cmd, expect in checks:
        try:
            ok, msg = _try(cmd, expect)
        except FileNotFoundError as e:
            ok, msg = False, str(e)[:70]
        failed += not ok
        print(f"  {'OK ' if ok else 'FAIL'} {name:14s} {msg}")
    script = Path(__file__).parent / "rscripts" / "check.R"
    if not runtime.present("rmeth"):
        print(f"  --  {'R + minfi':14s} not downloaded yet (fetched automatically on first methylation run)")
    elif script.exists():
        try:
            ok, msg = _try([*rscript(script)], "minfi")
        except FileNotFoundError as e:
            ok, msg = False, str(e)[:70]
        failed += not ok
        print(f"  {'OK ' if ok else 'FAIL'} {'R + minfi':14s} {msg}")
    print(f"  tools folder: {bundle_dir()}")
    print("all checks passed" if not failed else f"{failed} check(s) failed")
    return 1 if failed else 0
