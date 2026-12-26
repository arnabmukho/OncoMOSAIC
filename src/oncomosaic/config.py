"""Configuration loading and system resource auto-detection."""
from __future__ import annotations

import copy
import os
from importlib import resources
from pathlib import Path

import psutil
import yaml


def _data(name: str) -> dict:
    return yaml.safe_load(resources.files("oncomosaic.data").joinpath(name).read_text())


def _merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        out[k] = _merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


def load_config(user_file: str | Path | None = None, overrides: dict | None = None) -> dict:
    cfg = _data("defaults.yaml")
    if user_file:
        cfg = _merge(cfg, yaml.safe_load(Path(user_file).read_text()) or {})
    cfg = _merge(cfg, overrides or {})
    cfg["tools"] = _data("tools.yaml")
    cfg["reference"] = _data("reference.yaml")
    if isinstance(cfg["mode"], str):
        cfg["mode"] = [m.strip() for m in cfg["mode"].split(",")]
    if cfg["threads"] == "auto":
        cfg["threads"] = max(1, (psutil.cpu_count(logical=False) or os.cpu_count() or 2) - 1)
    if cfg["max_memory_gb"] == "auto":
        cfg["max_memory_gb"] = max(2, int(psutil.virtual_memory().available / 2**30 * 0.8))
    return cfg


def free_space_gb(path: Path) -> float:
    path.mkdir(parents=True, exist_ok=True)
    return psutil.disk_usage(str(path)).free / 2**30


def default_home() -> Path:
    base = Path(os.environ.get("LOCALAPPDATA") or Path.home() / ".local" / "share")
    return base / "OncoMOSAIC"


def data_home() -> Path:
    """Where reference packs, analysis engines and Linux tools live.

    Order: $ONCOMOSAIC_HOME (set per run from --data-dir or the automatic choice below; on HPC a
    shared project folder) > the folder saved with 'oncomosaic setup --data-dir' or in the app >
    the per-user default."""
    if os.environ.get("ONCOMOSAIC_HOME"):
        return Path(os.environ["ONCOMOSAIC_HOME"])
    from . import settings
    saved = settings.get("data_dir") or installer_home()
    return Path(saved) if saved else default_home()


def installer_home() -> str:
    """The data folder chosen in the Windows installer (data_dir.txt next to the program)."""
    import sys
    if not getattr(sys, "frozen", False):
        return ""
    try:
        return (Path(sys.executable).parent / "data_dir.txt").read_text("utf-8-sig").strip()
    except OSError:
        return ""


def explicit_home() -> bool:
    from . import settings
    return bool(os.environ.get("ONCOMOSAIC_HOME") or settings.get("data_dir") or installer_home())


def _volume(p: Path):
    p = Path(p).resolve()
    while not p.exists() and p != p.parent:
        p = p.parent
    if os.name == "nt":
        return (p.drive or str(p)[:2]).upper()
    return os.stat(p).st_dev


def _mount_root(p: Path) -> Path:
    p = Path(p).resolve()
    if os.name == "nt":
        return Path(p.anchor)
    dev = os.stat(p).st_dev
    while p != p.parent and os.stat(p.parent).st_dev == dev:
        p = p.parent
    return p


def _writable(d: Path) -> bool:
    try:
        d.mkdir(parents=True, exist_ok=True)
        probe = d / ".write_test"
        probe.write_text("ok"); probe.unlink()
        return True
    except OSError:
        return False


def home_for(results: Path) -> Path:
    """No data folder chosen: keep reference, engines and tools on the same drive as the results,
    so a user who picks another drive never has C: (or a small /home) filled behind their back."""
    default = default_home()
    results = Path(results).resolve()
    results.mkdir(parents=True, exist_ok=True)
    if _volume(results) == _volume(default):
        return default
    for cand in (_mount_root(results) / "OncoMOSAIC_data", results.parent / "OncoMOSAIC_data"):
        if _writable(cand):
            return cand
    return default


def use_scratch(tmp: Path) -> None:
    """Send every temporary file (Python, Java, R, samtools, bcftools, GATK) to `tmp`."""
    import tempfile
    tmp = Path(tmp)
    tmp.mkdir(parents=True, exist_ok=True)
    for k in ("ONCOMOSAIC_TMP", "TMPDIR", "TMP", "TEMP"):
        os.environ[k] = str(tmp)
    tempfile.tempdir = str(tmp)


def set_path(cfg: dict, dotted: str, value: str) -> None:
    """--set dna.somatic.min_vaf=0.02 ; values are parsed as YAML (numbers, booleans, lists)."""
    import yaml
    keys = dotted.split(".")
    node = cfg
    for k in keys[:-1]:
        if k not in node or not isinstance(node[k], dict):
            raise KeyError(f"unknown option '{dotted}' (see 'oncomosaic options')")
        node = node[k]
    if keys[-1] not in node:
        raise KeyError(f"unknown option '{dotted}' (see 'oncomosaic options')")
    node[keys[-1]] = yaml.safe_load(value)
