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
