"""Reference bundle paths (GRCh38 + GENCODE) and first-run download."""
from __future__ import annotations

import hashlib
import json
import os
import urllib.request
from pathlib import Path

REPO = "arnabmukho/OncoMOSAIC"


def default_dir() -> Path:
    base = os.environ.get("ONCOMOSAIC_REF")
    if base:
        return Path(base)
    home = Path(os.environ.get("LOCALAPPDATA") or Path.home() / ".local" / "share")
    return home / "OncoMOSAIC" / "reference"


class Reference:
    def __init__(self, cfg: dict, root: Path | None = None):
        self.cfg = cfg["reference"]
        self.root = Path(root) if root else default_dir()

    def _p(self, rel: str) -> Path:
        return self.root / rel

    @property
    def fasta(self) -> Path: return self._p(self.cfg["genome"])
    @property
    def gtf(self) -> Path: return self._p(self.cfg["annotation"])
    @property
    def bwa_index(self) -> Path: return self._p(self.cfg["indexes"]["bwa"])
    @property
    def hisat2_index(self) -> Path: return self._p(self.cfg["indexes"]["hisat2"])

    def known(self, key: str) -> Path:
        return self._p(self.cfg["known_sites"][key])

    def installed(self) -> bool:
        return (self.root / "MANIFEST.json").exists()


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(ref: Reference, progress=print) -> None:
    """Fetch split archive parts from the reference release, verify, reassemble, extract."""
    import tarfile
    tag = ref.cfg["bundle_release_tag"]
    api = f"https://api.github.com/repos/{REPO}/releases/tags/{tag}"
    with urllib.request.urlopen(api) as r:
        assets = {a["name"]: a["browser_download_url"] for a in json.load(r)["assets"]}
    with urllib.request.urlopen(assets["parts.json"]) as r:
        parts = json.load(r)          # [{"name":..., "sha256":...}, ...] + archive name
    ref.root.mkdir(parents=True, exist_ok=True)
    archive = ref.root / parts["archive"]
    with archive.open("wb") as out:
        for i, part in enumerate(parts["parts"], 1):
            dest = ref.root / part["name"]
            if not (dest.exists() and _sha256(dest) == part["sha256"]):
                progress(f"downloading {part['name']} ({i}/{len(parts['parts'])})")
                urllib.request.urlretrieve(assets[part["name"]], dest)
                if _sha256(dest) != part["sha256"]:
                    raise IOError(f"checksum mismatch: {part['name']}")
            with dest.open("rb") as fh:
                while chunk := fh.read(1 << 24):
                    out.write(chunk)
            dest.unlink()             # free disk as we go
    progress("extracting reference bundle")
    with tarfile.open(archive) as tf:
        tf.extractall(ref.root, filter="data")
    archive.unlink()
