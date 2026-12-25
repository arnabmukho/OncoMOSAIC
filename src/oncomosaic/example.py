"""Bundled example data ("Try example"): a small real tumor/normal WES + RNA + 450K set.

The installer ships it read-only in <app>/example; it is copied to a writable folder before use.
Source/development installs fetch the same archive from the reference release."""
from __future__ import annotations

import shutil
import tarfile
from pathlib import Path

from .tools import bundle_dir

ASSET = "oncomosaic-example-data.tar.gz"


def bundled() -> Path | None:
    for d in (bundle_dir().parent / "example", bundle_dir() / "example"):
        if (d / "samplesheet.csv").exists():
            return d
    return None


def default_target() -> Path:
    """Current folder (the CLI) -- never silently the home folder on the system drive."""
    return Path.cwd() / "OncoMOSAIC_example"


def prepare(dest: Path | None = None) -> Path:
    """Copy (or download) the example into `dest`; return the samplesheet path."""
    dest = Path(dest or default_target())
    if (dest / "samplesheet.csv").exists():
        return dest / "samplesheet.csv"
    dest.mkdir(parents=True, exist_ok=True)
    src = bundled()
    if src:
        shutil.copytree(src, dest, dirs_exist_ok=True)
    else:
        from .download import fetch
        from .reference import REPO
        tgz = fetch(f"https://github.com/{REPO}/releases/download/reference-GRCh38-gencode50/{ASSET}", dest / ASSET)
        with tarfile.open(tgz) as tf:
            tf.extractall(dest, filter="data")
        tgz.unlink()
    return dest / "samplesheet.csv"
