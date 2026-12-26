"""Linux-only tools (STAR, Strelka2, DeepVariant, VEP) from the 'extras' engine.

Linux: a relocatable folder of conda-packed environments, downloaded on first use and run natively.
Windows: the same folder, unpacked into the data folder and run inside the user's existing WSL
distribution (or OncoMOSAIC's private image when there is none), called through wsl.exe with paths
translated. Same binaries on both, so results match."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

from . import runtime, wsl

ENVS = {"STAR": "main", "vep": "main", "configureStrelkaSomaticWorkflow.py": "strelka",
        "configureStrelkaGermlineWorkflow.py": "strelka"}
TOOLS_FOR = {"star": "STAR", "strelka2": "configureStrelkaSomaticWorkflow.py", "deepvariant": "dv",
             "vep": "vep"}
TAG = "extras-1"          # built and published once by .github/workflows/extras.yml (version-independent)


def wanted(cfg: dict, assays: set) -> bool:
    dna = assays & {"WES", "WGS", "TARGETED"}
    return bool(("RNA" in assays and cfg["rna"].get("aligner") == "star")
                or (dna and "strelka2" in cfg["dna"]["somatic"]["callers"])
                or (dna and "strelka2" in cfg["dna"]["germline"].get("callers", []))
                or (dna and cfg.get("annotation", {}).get("engine") == "vep"))


DV_PACK = "deepvariant-linux-x64"   # portable DeepVariant (no Docker/Apptainer), built by deepvariant-pack.yml


def dv_wanted(cfg: dict, assays: set) -> bool:
    return bool(assays & {"WES", "WGS", "TARGETED"}) and "deepvariant" in cfg["dna"]["germline"].get("callers", [])


def dv_root() -> Path:
    from .config import data_home
    return data_home() / "runtime" / TAG / DV_PACK / "deepvariant"


def ensure_deepvariant(progress=None) -> str:
    """Download DeepVariant once (only when it is selected). Runs natively on Linux and in the
    user's WSL distribution on Windows; nothing is installed system-wide."""
    if wsl.is_windows():
        from .config import data_home
        d = wsl.distro_for(data_home())
        install(DV_PACK, progress, extract_cmd=wsl.unpack_cmd(d))
        return f"DeepVariant in WSL distribution '{d}' (files in {dv_root()})"
    install(DV_PACK, progress)
    return f"DeepVariant (files in {dv_root()})"


def dv_model(model_type: str) -> str:
    return path(dv_root() / "root" / "opt" / "models" / model_type.lower())


def dv_cmd(step: str, *args) -> list:
    """One DeepVariant step (make_examples | call_variants | postprocess_variants)."""
    if wsl.is_windows():
        tmp = [f"TMPDIR={wsl.to_linux(os.environ['ONCOMOSAIC_TMP'])}"] if os.environ.get("ONCOMOSAIC_TMP") else []
        return wsl.wrap(["/usr/bin/env", *tmp, wsl.to_linux(dv_root() / "bin" / "dv"), step, *args])
    return [str(dv_root() / "bin" / "dv"), step, *map(str, args)]


def dv_make_examples(shards: int, log: Path, *args) -> None:
    """make_examples in parallel shards (what run_deepvariant does with GNU parallel)."""
    log.parent.mkdir(parents=True, exist_ok=True)
    procs = []
    with log.open("wb") as lf:
        for i in range(shards):
            procs.append(subprocess.Popen(dv_cmd("make_examples", *args, "--task", i), stdin=subprocess.DEVNULL,
                                          stdout=lf, stderr=subprocess.STDOUT,
                                          creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)))
        codes = [p.wait() for p in procs]
    if any(codes):
        raise RuntimeError(f"DeepVariant make_examples failed (exit {max(codes)}): "
                           + log.read_text("utf-8", "ignore")[-1500:])


def root() -> Path:
    from .config import data_home
    return data_home() / "runtime" / TAG / "extras-linux-x64"


def install(name: str, progress=None, extract_cmd=None) -> Path:
    """Download a pack published under the extras tag (resumable, checksummed)."""
    from .config import data_home
    from .reference import Reference
    base = data_home() / "runtime" / TAG
    marker = base / f".{name}.installed"
    if marker.exists() and not any((base / name).glob("*")):
        marker.unlink()                                  # emptied on purpose (e.g. image already imported)
    cfg = {"reference": {"bundle_release_tag": TAG, "packs": {}, "known_sites": {}}}
    Reference(cfg, base).install([name], progress, extract_cmd=extract_cmd)   # no-op when installed
    return base / name


def ensure(progress=None) -> str:
    if wsl.is_windows():
        from .config import data_home
        return wsl.ensure(data_home())
    d = install("extras-linux-x64", progress)
    stamp = d / ".unpacked"
    if not stamp.exists():                       # conda-pack: fix prefixes once after extraction
        for env in ("main", "strelka"):
            up = d / env / "bin" / "conda-unpack"
            if up.exists():
                subprocess.run([str(d / "main" / "bin" / "python"), str(up)], check=True, cwd=d / env)  # Python 3 from main (strelka env is Python 2)
        stamp.write_text("ok")
    return f"native Linux (tools in {d})"


def _with_env(env: str, argv: list) -> list:
    """Run with the environment's bin/ first on PATH, so `#!/usr/bin/env perl|python` scripts
    (VEP, Strelka2's workflow) use the bundled interpreter instead of the host's."""
    if wsl.is_windows():
        b = f"{wsl.active()[1]}/{env}/bin"
        tmp = [f"TMPDIR={wsl.to_linux(os.environ['ONCOMOSAIC_TMP'])}"] if os.environ.get("ONCOMOSAIC_TMP") else []
        return wsl.wrap(["/usr/bin/env", f"PATH={b}:/usr/local/bin:/usr/bin:/bin", *tmp, *argv])
    b = str(root() / env / "bin")
    return ["/usr/bin/env", f"PATH={b}{os.pathsep}{os.environ.get('PATH', '')}", *argv]


def cmd(tool: str, *args) -> list:
    env = ENVS[tool]
    if wsl.is_windows():
        return _with_env(env, [f"{wsl.active()[1]}/{env}/bin/{tool}", *args])
    return _with_env(env, [str(root() / env / "bin" / tool), *args])


def path(p) -> str:
    """A path as the extras tools see it (WSL path on Windows)."""
    return wsl.to_linux(p) if wsl.is_windows() else str(p)


def cmd_python(env: str) -> list:
    if wsl.is_windows():
        return _with_env(env, [f"{wsl.active()[1]}/{env}/bin/python"])
    return _with_env(env, [str(root() / env / "bin" / "python")])
