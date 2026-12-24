"""Linux-only tools (STAR, Strelka2, DeepVariant, VEP) from the 'extras' engine.

Linux: a relocatable folder of conda-packed environments, downloaded on first use and run natively.
Windows: the same environments inside OncoMOSAIC's private WSL2 image, called through wsl.exe with
paths translated. Same binaries on both, so results match."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

from . import runtime, wsl

ENVS = {"STAR": "main", "vep": "main", "configureStrelkaSomaticWorkflow.py": "strelka",
        "configureStrelkaGermlineWorkflow.py": "strelka"}
DV_IMAGE = "google/deepvariant:1.6.1"
TOOLS_FOR = {"star": "STAR", "strelka2": "configureStrelkaSomaticWorkflow.py", "deepvariant": "run_deepvariant",
             "vep": "vep"}
WSL_ROOT = "/opt/extras"
TAG = "extras-1"          # built and published once by .github/workflows/extras.yml (version-independent)


def wanted(cfg: dict, assays: set) -> bool:
    dna = assays & {"WES", "WGS", "TARGETED"}
    return bool(("RNA" in assays and cfg["rna"].get("aligner") == "star")
                or (dna and "strelka2" in cfg["dna"]["somatic"]["callers"])
                or (dna and "strelka2" in cfg["dna"]["germline"].get("callers", []))
                or (dna and cfg.get("annotation", {}).get("engine") == "vep"))


def container_runtime() -> str | None:
    """apptainer / singularity (HPC) or docker (desktops), for DeepVariant's official image."""
    import shutil
    for exe in ("apptainer", "singularity", "docker"):
        if shutil.which(exe):
            return exe
    return None


def deepvariant_cmd(mounts: list, *args) -> list:
    """run_deepvariant from the official image; every folder in 'mounts' is bound at the same path."""
    rt = container_runtime()
    if rt is None:
        raise RuntimeError("DeepVariant needs Apptainer/Singularity (HPC) or Docker. Install one, or choose "
                           "HaplotypeCaller / Strelka2 for germline calling.")
    dirs = sorted({str(Path(m).resolve()) for m in mounts})
    if rt == "docker":
        binds = []
        for d in dirs:
            binds += ["-v", f"{d}:{wsl.to_linux(d) if wsl.is_windows() else d}"]
        conv = [wsl.to_linux(a) if wsl.is_windows() and isinstance(a, (str, os.PathLike)) and ":" in str(a)[1:3]
                else str(a) for a in args]
        uid = [] if wsl.is_windows() else ["-u", f"{os.getuid()}:{os.getgid()}"]
        return ["docker", "run", "--rm", *uid, *binds, DV_IMAGE, "/opt/deepvariant/bin/run_deepvariant", *conv]
    binds = sum((["-B", d] for d in dirs), [])
    return [rt, "exec", *binds, f"docker://{DV_IMAGE}", "/opt/deepvariant/bin/run_deepvariant", *map(str, args)]


def root() -> Path:
    from .config import data_home
    return data_home() / "runtime" / TAG / "extras-linux-x64"


def install(name: str, progress=None) -> Path:
    """Download a pack published under the extras tag (resumable, checksummed)."""
    from .config import data_home
    from .reference import Reference
    base = data_home() / "runtime" / TAG
    cfg = {"reference": {"bundle_release_tag": TAG, "packs": {}, "known_sites": {}}}
    Reference(cfg, base).install([name], progress)      # no-op when already installed
    return base / name


def ensure(progress=None) -> None:
    if wsl.is_windows():
        from .config import data_home
        wsl.ensure(data_home())
        return
    d = install("extras-linux-x64", progress)
    stamp = d / ".unpacked"
    if not stamp.exists():                       # conda-pack: fix prefixes once after extraction
        for env in ("main", "strelka"):
            up = d / env / "bin" / "conda-unpack"
            if up.exists():
                subprocess.run([str(d / "main" / "bin" / "python"), str(up)], check=True, cwd=d / env)  # Python 3 from main (strelka env is Python 2)
        stamp.write_text("ok")


def _with_env(env: str, argv: list) -> list:
    """Run with the environment's bin/ first on PATH, so `#!/usr/bin/env perl|python` scripts
    (VEP, Strelka2's workflow) use the bundled interpreter instead of the host's."""
    if wsl.is_windows():
        b = f"{WSL_ROOT}/{env}/bin"
        return wsl.wrap(["/usr/bin/env", f"PATH={b}:/usr/local/bin:/usr/bin:/bin", *argv])
    b = str(root() / env / "bin")
    return ["/usr/bin/env", f"PATH={b}{os.pathsep}{os.environ.get('PATH', '')}", *argv]


def cmd(tool: str, *args) -> list:
    env = ENVS[tool]
    if wsl.is_windows():
        return _with_env(env, [f"{WSL_ROOT}/{env}/bin/{tool}", *args])
    return _with_env(env, [str(root() / env / "bin" / tool), *args])


def path(p) -> str:
    """A path as the extras tools see it (WSL path on Windows)."""
    return wsl.to_linux(p) if wsl.is_windows() else str(p)


def cmd_python(env: str) -> list:
    if wsl.is_windows():
        return _with_env(env, [f"{WSL_ROOT}/{env}/bin/python"])
    return _with_env(env, [str(root() / env / "bin" / "python")])
