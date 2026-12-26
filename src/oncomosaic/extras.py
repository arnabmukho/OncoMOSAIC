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
DV_IMAGE = "google/deepvariant:1.6.1"
TOOLS_FOR = {"star": "STAR", "strelka2": "configureStrelkaSomaticWorkflow.py", "deepvariant": "run_deepvariant",
             "vep": "vep"}
TAG = "extras-1"          # built and published once by .github/workflows/extras.yml (version-independent)


def wanted(cfg: dict, assays: set) -> bool:
    dna = assays & {"WES", "WGS", "TARGETED"}
    return bool(("RNA" in assays and cfg["rna"].get("aligner") == "star")
                or (dna and "strelka2" in cfg["dna"]["somatic"]["callers"])
                or (dna and "strelka2" in cfg["dna"]["germline"].get("callers", []))
                or (dna and cfg.get("annotation", {}).get("engine") == "vep"))


def container_runtime() -> str | None:
    """apptainer / singularity (HPC) or docker (desktops), for DeepVariant's official image.
    Docker counts only when this user can reach the daemon (installed is not enough)."""
    import shutil
    import subprocess
    for exe in ("apptainer", "singularity"):
        if shutil.which(exe):
            return exe
    if shutil.which("docker"):
        try:
            ok = subprocess.run(["docker", "info"], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                stderr=subprocess.DEVNULL, timeout=60).returncode == 0
        except (OSError, subprocess.TimeoutExpired):
            ok = False
        return "docker" if ok else None
    return None


def container_problem() -> str:
    """Plain-language reason DeepVariant cannot start, or '' when it can."""
    import shutil
    if container_runtime():
        return ""
    if shutil.which("docker"):
        return ("DeepVariant runs in Docker, which is installed but not usable by this user (the Docker service "
                "is stopped, or your account is not in the 'docker' group). Fix: sudo systemctl start docker; "
                "sudo usermod -aG docker $USER; then log out and back in. Or choose HaplotypeCaller / Strelka2.")
    return ("DeepVariant needs Docker (desktops) or Apptainer/Singularity (HPC), and neither is installed. "
            "Install one, or choose HaplotypeCaller / Strelka2 for germline calling.")


def deepvariant_cmd(mounts: list, *args) -> list:
    """run_deepvariant from the official image; every folder in 'mounts' is bound at the same path."""
    rt = container_runtime()
    if rt is None:
        raise RuntimeError(container_problem())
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
