"""Optional WSL2 backend for Linux-only tools (Strelka2, STAR, VEP) on Windows.

Order of preference, so nothing is installed that the user already has:
  1. an existing Linux distribution (the user's Ubuntu, Debian, ...): OncoMOSAIC only unpacks its
     tool folder into the data folder on the drive the user chose and runs it from there through
     wsl.exe. Nothing is written inside the distribution itself.
  2. WSL2 is on but no distribution exists: a small private image named 'OncoMOSAIC' is imported,
     with its disk file in the data folder (not on C:).
  3. WSL2 is off: Windows' own administrator prompt to turn it on (never in silent installs).

The same Linux binaries run here and on native Linux, so results stay identical across systems.
"""
from __future__ import annotations

import logging
import os
import re
import subprocess
import sys
from pathlib import Path, PureWindowsPath

log = logging.getLogger("oncomosaic")
DISTRO = "OncoMOSAIC"                    # private image, used only when the user has no distribution
OWN_ROOT = "/opt/extras"                 # tool folder inside that image
# container-engine helpers and our own image are never used for running tools
SKIP = re.compile(r"^(docker-desktop(-data)?|rancher-desktop(-data)?|podman-machine.*|OncoMOSAIC)$", re.I)
RESTART_EXIT = 3010                      # Windows: "success, restart required"


def is_windows() -> bool:
    return sys.platform.startswith("win")


class WslNeedsRestart(RuntimeError):
    pass


def _wsl(*args, **kw) -> subprocess.CompletedProcess:
    # stdin from NUL: without WSL, wsl.exe can wait for a keypress ("press any key to install").
    # No console window flashes up when called from the desktop app.
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    return subprocess.run(["wsl.exe", *args], capture_output=True, stdin=subprocess.DEVNULL,
                          creationflags=flags, **kw)


def _text(b: bytes) -> str:
    """wsl.exe prints UTF-16 for its own messages and UTF-8 for Linux programs."""
    if b[:2] == b"\xff\xfe" or (len(b) > 1 and b[1:2] == b"\x00"):
        return b.decode("utf-16-le", "ignore").replace("\x00", "")
    return b.decode("utf-8", "ignore")


def platform_ready() -> bool:
    if not is_windows():
        return False
    try:
        return _wsl("--status", timeout=30).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def distros() -> list[dict]:
    """Installed distributions: [{'name', 'default', 'version'}] from `wsl --list --verbose`."""
    try:
        out = _text(_wsl("--list", "--verbose", timeout=30).stdout)
    except (OSError, subprocess.TimeoutExpired):
        return []
    rows = []
    for line in out.splitlines()[1:]:
        m = re.match(r"^\s*(\*)?\s*(\S+)\s+\S+\s+(\d)\s*$", line)
        if m:
            rows.append({"name": m.group(2), "default": bool(m.group(1)), "version": int(m.group(3))})
    return rows


def user_distro() -> str | None:
    """The user's own distribution to run the tools in: $ONCOMOSAIC_WSL_DISTRO, the saved choice,
    else the default WSL2 distribution, else any WSL2 one, else any WSL1 one."""
    from . import settings
    rows = [r for r in distros() if not SKIP.match(r["name"])]
    names = {r["name"] for r in rows}
    for want in (os.environ.get("ONCOMOSAIC_WSL_DISTRO"), settings.get("wsl_distro")):
        if want and want in names:
            return want
    for pick in (lambda r: r["default"] and r["version"] == 2, lambda r: r["version"] == 2, lambda r: True):
        for r in rows:
            if pick(r):
                return r["name"]
    return None


def own_image_present() -> bool:
    return any(r["name"] == DISTRO for r in distros())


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
                           "The core pipeline works without it; only STAR, Strelka2 and VEP need WSL2.")
    if platform_ready():
        return True
    raise WslNeedsRestart("WSL2 has been enabled. Restart Windows once, then run the analysis again.")


# ---------------------------------------------------------------- which distribution runs the tools
_ACTIVE: dict = {}


def active() -> tuple[str, str]:
    """(distribution, Linux path of the tool folder) chosen by ensure(); falls back to the saved choice."""
    if not _ACTIVE:
        from . import settings
        d = settings.get("wsl_distro")
        if d and d != DISTRO:
            from .extras import root
            _ACTIVE.update(distro=d, root=to_linux(root()))
        else:
            _ACTIVE.update(distro=DISTRO, root=OWN_ROOT)
    return _ACTIVE["distro"], _ACTIVE["root"]


def distro_for(data_dir: Path) -> str:
    """A distribution to run Linux programs in: the user's own, else OncoMOSAIC's private image
    (imported onto the data drive). Selects it for wrap()."""
    from . import extras, settings
    enable_platform()
    d = user_distro()
    if d:
        _ACTIVE.update(distro=d, root=to_linux(extras.root()))
        return d
    _import_private(data_dir)
    settings.put("wsl_distro", DISTRO)
    _ACTIVE.update(distro=DISTRO, root=OWN_ROOT)
    return DISTRO


def _import_private(data_dir: Path) -> None:
    from . import extras
    if own_image_present():
        return
    image = next(extras.install("wsl-linux-x64").glob("*.tar*"))
    target = data_dir / "wsl"
    target.mkdir(parents=True, exist_ok=True)
    log.info("Linux tools: no WSL distribution found; importing OncoMOSAIC's small Linux image into %s", target)
    r = _wsl("--import", DISTRO, str(target), str(image), "--version", "2", timeout=3600)
    if r.returncode != 0:
        raise RuntimeError("could not import the OncoMOSAIC WSL image: " + _text(r.stderr))
    image.unlink(missing_ok=True)              # the imported disk replaces the archive


def unpack_cmd(distro: str):
    """extract_cmd for Reference.install: Linux tar inside the distribution keeps links and modes."""
    return lambda dest: ["wsl.exe", "-d", distro, "--", "sh", "-c",
                         f"mkdir -p '{to_linux(dest)}' && tar -x --no-same-owner -C '{to_linux(dest)}'"]


def ensure(data_dir: Path) -> str:
    """Make the Linux tools runnable. Returns a one-line description of what is used."""
    from . import extras, settings
    enable_platform()
    d = user_distro()
    if d:
        tools = extras.root()
        if not (tools / ".unpacked").exists():
            log.info("Linux tools: using your existing WSL distribution '%s'; unpacking the tools into %s "
                     "(nothing is installed inside the distribution)", d, tools)
            extras.install("extras-linux-x64", extract_cmd=unpack_cmd(d))
            for env in ("main", "strelka"):        # conda-pack: fix prefixes once, Python 3 from 'main'
                r = _wsl("-d", d, "--", "sh", "-c",
                         f"cd '{to_linux(tools / env)}' && [ ! -e bin/conda-unpack ] || "
                         f"'{to_linux(tools / 'main' / 'bin' / 'python')}' bin/conda-unpack", timeout=3600)
                if r.returncode != 0:
                    raise RuntimeError(f"preparing the Linux tools in '{d}' failed: {_text(r.stderr)[-400:]}")
            (tools / ".unpacked").write_text("ok")
        settings.put("wsl_distro", d)
        _ACTIVE.update(distro=d, root=to_linux(tools))
        return f"WSL distribution '{d}' (tools in {tools})"
    # WSL2 is on but there is no distribution at all: import the private image onto the data drive
    _import_private(data_dir)
    settings.put("wsl_distro", DISTRO)
    _ACTIVE.update(distro=DISTRO, root=OWN_ROOT)
    return f"OncoMOSAIC's private WSL image (in {data_dir / 'wsl'})"


def to_linux(p) -> str:
    """C:\\data\\x.bam -> /mnt/c/data/x.bam"""
    s = str(p)
    if len(s) > 1 and s[1] == ":":
        w = PureWindowsPath(s)
        tail = "/" if s.endswith(("/", "\\")) else ""
        return "/mnt/" + w.drive[0].lower() + "/" + "/".join(w.parts[1:]) + tail
    return s.replace("\\", "/")


def wrap(cmd: list) -> list:
    """Prefix a Linux tool command so it runs inside the chosen distribution with mapped paths."""
    conv = [to_linux(a) if (isinstance(a, os.PathLike) or (isinstance(a, str) and len(a) > 2 and a[1:3] == ":\\"))
            else str(a) for a in cmd]
    return ["wsl.exe", "-d", active()[0], "--", *conv]
