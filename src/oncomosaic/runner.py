"""Minimal, dependency-free task engine: resumable, logs every command, frees disk early."""
from __future__ import annotations

import json
import logging
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Sequence

log = logging.getLogger("oncomosaic")


class Pipe(list):
    """Commands connected stdout->stdin, so no intermediate file ever touches the disk."""


Cmd = Sequence[str] | Callable[[], None] | Pipe


@dataclass
class Task:
    name: str
    outputs: list[Path]
    cmds: list[Cmd]
    inputs: list[Path] = field(default_factory=list)
    temp: list[Path] = field(default_factory=list)   # outputs deletable once all consumers finish
    stdout: Path | None = None                        # redirect stdout of the LAST command


class TaskError(RuntimeError):
    pass


class Runner:
    def __init__(self, outdir: Path, keep_intermediates: bool = False, dry_run: bool = False):
        self.outdir = outdir
        self.keep = keep_intermediates
        self.dry = dry_run
        self.tasks: list[Task] = []
        self.logdir = outdir / "logs"
        if not dry_run:
            self.logdir.mkdir(parents=True, exist_ok=True)

    def add(self, task: Task) -> Task:
        self.tasks.append(task)
        return task

    @staticmethod
    def _done(t: Task) -> bool:
        stamp = t.outputs[0].with_name(t.outputs[0].name + ".done") if t.outputs else None
        return bool(stamp and stamp.exists())

    def _consumers(self, p: Path) -> list[Task]:
        return [t for t in self.tasks if p in t.inputs]

    def run(self) -> None:
        finished: set[str] = set()
        log.info("plan %d tasks", len(self.tasks))
        for t in self.tasks:
            if self._done(t):
                log.info("skip (done) %s", t.name)
                finished.add(t.name)
                continue
            missing = [p for p in t.inputs if not p.exists()]
            if self.dry:                      # preview: print the commands, write nothing (real logs stay intact)
                log.info("would run %s", t.name)
                for c in t.cmds:
                    if callable(c):
                        log.info("    (python) %s", getattr(c, "__name__", c))
                    else:
                        stages = list(c) if isinstance(c, Pipe) else [c]
                        log.info("    $ %s", " | ".join(" ".join(map(str, x)) for x in stages))
                finished.add(t.name)
                continue
            if missing:
                raise TaskError(f"{t.name}: missing inputs {missing}")
            log.info("run %s", t.name)
            for o in t.outputs:
                o.parent.mkdir(parents=True, exist_ok=True)
            start = time.time()
            logfile = self.logdir / f"{t.name}.log"
            with logfile.open("w", encoding="utf-8") as lf:
                for i, c in enumerate(t.cmds):
                    if callable(c):
                        lf.write(f"# python: {getattr(c, '__name__', c)}\n")
                        if not self.dry:
                            c()
                        continue
                    stages = list(c) if isinstance(c, Pipe) else [c]
                    lf.write("$ " + " | ".join(" ".join(map(str, x)) for x in stages) + "\n")
                    lf.flush()
                    if self.dry:
                        continue
                    last = i == len(t.cmds) - 1
                    out = open(t.stdout, "wb") if (last and t.stdout) else lf
                    try:
                        rc = self._exec(stages, out, lf)
                    finally:
                        if out is not lf:
                            out.close()
                    if rc != 0:
                        raise TaskError(f"{t.name} failed (exit {rc}); see {logfile}")
            if not self.dry:
                stamp = t.outputs[0].with_name(t.outputs[0].name + ".done")
                stamp.write_text(json.dumps({"seconds": round(time.time() - start, 1)}))
            finished.add(t.name)
            self._cleanup(finished)

    @staticmethod
    def _exec(stages, out, lf) -> int:
        procs, prev = [], None
        for k, st in enumerate(stages):
            p = subprocess.Popen(list(map(str, st)), stdin=prev,
                                 stdout=out if k == len(stages) - 1 else subprocess.PIPE, stderr=lf)
            if prev is not None:
                prev.close()           # let upstream receive SIGPIPE if downstream dies
            prev = p.stdout
            procs.append(p)
        rcs = [p.wait() for p in procs]
        return next((rc for rc in rcs if rc != 0), 0)

    def _cleanup(self, finished: set[str]) -> None:
        if self.keep or self.dry:
            return
        for t in self.tasks:
            for p in t.temp:
                if p.exists() and all(c.name in finished for c in self._consumers(p)):
                    log.info("free %s", p)
                    p.unlink()
