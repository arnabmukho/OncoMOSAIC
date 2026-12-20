"""Run before anything else in the frozen app.

PyInstaller points LD_LIBRARY_PATH at its private library folder so the frozen Python can load. Child
processes (R's launcher, sed, coreutils, the aligners) must not inherit it, or they pick up the bundle's
older copies of system libraries. The current process is unaffected: the dynamic loader read the variable
at start-up already."""
import os
import sys

if getattr(sys, "frozen", False) and sys.platform.startswith("linux"):
    for var in ("LD_LIBRARY_PATH", "LD_PRELOAD"):
        orig = os.environ.pop(var + "_ORIG", None)
        if orig:
            os.environ[var] = orig
        else:
            os.environ.pop(var, None)
