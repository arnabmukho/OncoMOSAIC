"""Tiny per-user settings file (a few bytes): the chosen data folder and WSL distribution.

Everything large (reference packs, engines, Linux tools, temporary files) lives in the data folder
or the results folder the user picks, never here."""
from __future__ import annotations

import json
import os
from pathlib import Path


def _file() -> Path:
    if os.name == "nt":
        base = Path(os.environ.get("APPDATA") or Path.home() / "AppData" / "Roaming")
        return base / "OncoMOSAIC" / "settings.json"
    base = Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config")
    return base / "oncomosaic" / "settings.json"


def load() -> dict:
    try:
        return json.loads(_file().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def get(key: str, default=None):
    return load().get(key, default)


def put(key: str, value) -> None:
    d = load()
    if value in (None, ""):
        d.pop(key, None)
    else:
        d[key] = value
    f = _file()
    try:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(d, indent=1), encoding="utf-8")
    except OSError:
        pass
