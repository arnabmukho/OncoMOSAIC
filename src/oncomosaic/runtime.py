"""Analysis engines downloaded on first use, so the installer stays small (~200 MB).

  java-<platform>  : Java runtime + GATK + VarScan2 + FastQC   (any FASTQ analysis)
  rmeth-<platform> : portable R + minfi + GRCh38 probe manifests (methylation arrays)

They are published as checksummed release assets under a tag tied to the app build, installed once
into the user's data folder and found by tools.py exactly like the bundled tools. Nothing is fetched
for analyses that do not need it."""
from __future__ import annotations

import logging
import os
from pathlib import Path

from . import __version__

log = logging.getLogger("oncomosaic")
PLATFORM = "windows-x64" if os.name == "nt" else "linux-x64"
PACKS = ("java", "rmeth")


def _bundle() -> Path:
    from .tools import bundle_dir
    return bundle_dir()


def tag() -> str:
    f = _bundle() / "RUNTIME_TAG"
    return f.read_text().strip() if f.exists() else f"runtime-{__version__}"


def root() -> Path:
    if os.environ.get("ONCOMOSAIC_RUNTIME"):
        return Path(os.environ["ONCOMOSAIC_RUNTIME"])
    from .config import data_home
    return data_home() / "runtime" / tag()


def pack_name(p: str) -> str:
    return f"{p}-{PLATFORM}"


def pack_dir(p: str) -> Path:
    return root() / pack_name(p)


def search_dirs() -> list[Path]:
    """Bundled tools first (full/offline builds), then downloaded runtime packs."""
    return [_bundle(), *(pack_dir(p) for p in PACKS)]


def needed(assays: set[str], has_fastq: bool) -> list[str]:
    out = []
    if has_fastq:
        out.append("java")
    if any(a.startswith("METH") for a in assays) or assays & {"RNA", "WES", "WGS", "TARGETED"}:
        # R engine: minfi (arrays), DESeq2/edgeR/limma (RNA), maftools (somatic MAF plots)
        out.append("rmeth")
    return out


def present(p: str) -> bool:
    probe = {"java": ("jre",), "rmeth": ("R",)}[p]
    return any((d / probe[0]).exists() for d in (_bundle(), pack_dir(p)))


def ensure(packs: list[str], progress=None) -> None:
    todo = [p for p in packs if not present(p)]
    if not todo:
        return
    store = _Store()
    for p in todo:
        log.info("first use: downloading analysis engine '%s' (one time)", pack_name(p))
        store.install([pack_name(p)], progress)


def ensure_named(name: str, progress=None) -> Path:
    """Install a platform-fixed pack (e.g. 'wsl-linux-x64') once and return its folder."""
    d = root() / name
    if not d.exists() or not any(d.iterdir()):
        log.info("first use: downloading '%s' (one time)", name)
        _Store().install([name], progress)
    return d


class _Store:
    """Reuses the reference installer (resumable, checksummed, streamed) with a different tag/root."""
    def __init__(self):
        from .reference import Reference
        cfg = {"reference": {"bundle_release_tag": tag(), "packs": {}, "known_sites": {}}}
        self.r = Reference(cfg, root())

    def install(self, packs, progress=None):
        self.r.install(packs, progress)
