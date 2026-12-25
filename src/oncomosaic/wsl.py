"""Optional WSL2 backend for Linux-only tools (Strelka2, DeepVariant, STAR) on Windows.

The installer enables the WSL2 platform; on first use OncoMOSAIC imports its own small Linux image
(published per version, checksummed) as a private distribution named 'OncoMOSAIC'. The same Linux
binaries run here and on native Linux, so results stay identical across systems.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path, PureWindowsPath

DISTRO = "OncoMOSAIC"


def is_windows() -> bool:
    return sys.platform.startswith("win")


RESTART_EXIT = 3010     # Windows: "success, restart required"


class WslNeedsRestart(RuntimeError):
    pass


def _wsl(*args, **kw) -> subprocess.CompletedProcess:
    # stdin from NUL: without WSL, wsl.exe can wait for a keypress ("press any key to install").
    # No console window flashes up when called from the desktop app.
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    return subprocess.run(["wsl.exe", *args], capture_output=True, stdin=subprocess.DEVNULL,
                          creationflags=flags, **kw)


def platform_ready() -> bool:
    if not is_windows():
        return False
    try:
        return _wsl("--status", timeout=30).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def distro_ready() -> bool:
    try:
        out = _wsl("--list", "--quiet", timeout=30).stdout
    except (OSError, subprocess.TimeoutExpired):
        return False
    names = out.decode("utf-16-le", "ignore").replace("\x00", "").split()
    return DISTRO in names


def enable_platform() -> bool:
    """Turn on the WSL2 platform (Windows shows its administrator prompt). Returns True when WSL2 is
    usable now; raises WslNeedsRestart when Windows must restart first, RuntimeError on refusal."""
    if platform_ready():
        return True
    ps = ("$p = Start-Process -FilePath wsl.exe -ArgumentList '--install','--no-distribution' "
          "-Verb RunAs -Wait -PassThru; exit $p.ExitCode")
    try:
        r = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-Command", ps],
                           capture_output=True, stdin=subprocess.DEVNULL,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0), timeout=1800)
    except (OSError, subprocess.TimeoutExpired) as e:
        raise RuntimeError(f"could not start the WSL2 setup: {e}")
    if r.returncode not in (0, RESTART_EXIT):
        raise RuntimeError("WSL2 was not enabled (the administrator prompt was declined or Windows refused). "
                           "The core pipeline works without it; only STAR, Strelka2, DeepVariant and VEP need WSL2.")
    if platform_ready():
        return True
    raise WslNeedsRestart("WSL2 has been enabled. Restart Windows once, then run the analysis again.")


def ensure(data_dir: Path) -> None:
    """Enable WSL2 if needed and import the OncoMOSAIC Linux image on first use."""
    enable_platform()
    if distro_ready():
        return
    from . import extras
    image = next(extras.install("wsl-linux-x64").glob("*.tar*"))
    target = data_dir / "wsl"
    target.mkdir(parents=True, exist_ok=True)
    r = _wsl("--import", DISTRO, str(target), str(image), "--version", "2", timeout=3600)
    if r.returncode != 0:
        raise RuntimeError("could not import the OncoMOSAIC WSL image: " + r.stderr.decode("utf-16-le", "ignore"))


def to_linux(p) -> str:
    """C:\\data\\x.bam -> /mnt/c/data/x.bam"""
    s = str(p)
    if len(s) > 1 and s[1] == ":":
        w = PureWindowsPath(s)
        tail = "/" if s.endswith(("/", "\\")) else ""
        return "/mnt/" + w.drive[0].lower() + "/" + "/".join(w.parts[1:]) + tail
    return s.replace("\\", "/")


def wrap(cmd: list) -> list:
    """Prefix a Linux tool command so it runs inside the OncoMOSAIC distribution with mapped paths."""
    conv = [to_linux(a) if (isinstance(a, os.PathLike) or (isinstance(a, str) and len(a) > 2 and a[1:3] == ":\\"))
            else str(a) for a in cmd]
    return ["wsl.exe", "-d", DISTRO, "--", *conv]
