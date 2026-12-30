"""Locate bundled tool binaries identically on Linux and Windows."""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

EXE = ".exe" if os.name == "nt" else ""


def app_root() -> Path:
    """Root of the installed app (PyInstaller bundle or source tree)."""
    if getattr(sys, "frozen", False):
        return Path(getattr(sys, "_MEIPASS", Path(sys.executable).parent))
    return Path(__file__).resolve().parents[2]


def bundle_dir() -> Path:
    if os.environ.get("ONCOMOSAIC_TOOLS"):
        return Path(os.environ["ONCOMOSAIC_TOOLS"])
    if getattr(sys, "frozen", False):                # tools/ sits next to the executables
        return Path(sys.executable).resolve().parent / "tools"
    return app_root() / "tools"


ALIASES = {"hisat2": "hisat2-align-s", "hisat2-build": "hisat2-build-s"}


def _dirs() -> list[Path]:
    from .runtime import search_dirs
    return search_dirs()


def locate(rel: str) -> Path:
    """First existing <dir>/<rel> over bundle + runtime packs; else the expected runtime location
    (so dry runs can print commands before the engine has been downloaded)."""
    for d in _dirs():
        if (d / rel).exists():
            return d / rel
    from .runtime import pack_dir
    return pack_dir("rmeth" if rel.startswith(("R", "share/infinium")) else "java") / rel


def find(name: str) -> str:
    """Return the path of a native tool, preferring the bundled copy."""
    if name == "java":
        return str(locate(f"jre/bin/java{EXE}"))
    name = ALIASES.get(name, name)
    for cand in (bundle_dir() / "bin" / f"{name}{EXE}", bundle_dir() / "bin" / name):
        if cand.exists():
            return str(cand)
    found = shutil.which(name)
    if found:
        return found
    if os.environ.get("ONCOMOSAIC_DRY_RUN") == "1":   # a preview only prints commands
        return name
    raise FileNotFoundError(f"required tool '{name}' not found in {bundle_dir()/'bin'} or PATH")


def java_jar(jar: str) -> list[str]:
    """Command prefix for a bundled Java tool (GATK, Picard, VarScan, FastQC)."""
    java = find("java")
    path = locate(f"share/{jar}")
    return [java, "-XX:+UseSerialGC", f"-Djava.io.tmpdir={scratch()}", "-jar", str(path)]


def fastqc(threads: int, outdir, fastqs) -> list:
    """FastQC launched directly through the bundled JRE (no Perl wrapper needed on Windows)."""
    d = locate("share/FastQC")
    cp = os.pathsep.join([str(d), str(d / "*")])
    return [find("java"), "-Xmx1g", "-Djava.awt.headless=true", f"-Dfastqc.output_dir={outdir}",
            f"-Dfastqc.threads={threads}", "-Dfastqc.quiet=true", "-cp", cp,
            "uk.ac.babraham.FastQC.FastQCApplication", *map(str, fastqs)]


def r_home() -> Path:
    base = locate("R")
    return base if os.name == "nt" else base / "lib" / "R"


def rscript(script) -> list:
    """Command prefix that runs an R script with the bundled, relocatable R."""
    home = r_home()
    if os.name == "nt":
        exe = home / "bin" / "x64" / "Rscript.exe"
        return [str(exe), "--vanilla", str(script)]
    exe = home / "bin" / "R"                      # relocatable launcher (Rscript has a fixed prefix)
    # Not --vanilla: the bundled etc/Rprofile.site must load (portability shims). User profiles stay off.
    return [str(exe), "--no-echo", "--no-save", "--no-restore", "--no-init-file", "--no-environ",
            f"--file={script}", "--args"]


def infinium_dir() -> Path:
    return locate("share/infinium")


def scratch() -> str:
    """Temporary folder of the current run (inside the results folder unless --tmp is given)."""
    import tempfile
    return os.environ.get("ONCOMOSAIC_TMP") or tempfile.gettempdir()


def sort_tmp() -> str:
    """bcftools sort -T prefix: without it bcftools writes to /tmp (or C:\\Windows\\Temp)."""
    return os.path.join(scratch(), "bcftools.XXXXXX")
