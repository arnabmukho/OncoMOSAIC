"""Locate bundled tool binaries identically on Linux and Windows."""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

EXE = ".exe" if os.name == "nt" else ""


def app_root() -> Path:
    """Root of the installed app (PyInstaller bundle or source tree)."""
    if getattr(sys, "frozen", False):
        return Path(getattr(sys, "_MEIPASS", Path(sys.executable).parent))
    return Path(__file__).resolve().parents[2]


def bundle_dir() -> Path:
    return Path(os.environ.get("ONCOMOSAIC_TOOLS", app_root() / "tools"))


def find(name: str) -> str:
    """Return the path of a native tool, preferring the bundled copy."""
    for cand in (bundle_dir() / "bin" / f"{name}{EXE}", bundle_dir() / "bin" / name):
        if cand.exists():
            return str(cand)
    found = shutil.which(name)
    if found:
        return found
    raise FileNotFoundError(f"required tool '{name}' not found in {bundle_dir()/'bin'} or PATH")


def java_jar(jar: str) -> list[str]:
    """Command prefix for a bundled Java tool (GATK, Picard, VarScan, FastQC)."""
    java = find("java")
    path = bundle_dir() / "share" / jar
    if not path.exists():
        raise FileNotFoundError(f"bundled jar not found: {path}")
    return [java, "-XX:+UseSerialGC", f"-Djava.io.tmpdir={os.environ.get('ONCOMOSAIC_TMP', '.')}", "-jar", str(path)]


def rscript() -> str:
    return find("Rscript")
