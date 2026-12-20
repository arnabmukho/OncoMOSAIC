"""Illumina 450K / EPIC methylation arrays via bundled R (minfi)."""
from __future__ import annotations

import csv
from importlib import resources
from pathlib import Path

from ..runner import Runner, Task
from ..tools import infinium_dir, rscript


def add(r: Runner, samples: list, cfg: dict, out: Path, anno_lib: Path | None = None) -> None:
    by_array: dict[str, list] = {}
    for s in samples:
        by_array.setdefault(s.assay, []).append(s)
    m = cfg["methylation"]
    script = Path(str(resources.files("oncomosaic.rscripts").joinpath("methylation.R")))
    for array, ss in by_array.items():
        d = out / "methylation" / array
        sheet = d / "idat_sheet.tsv"

        def write_sheet(ss=ss, sheet=sheet):
            sheet.parent.mkdir(parents=True, exist_ok=True)
            with sheet.open("w", newline="") as fh:
                w = csv.writer(fh, delimiter="\t", lineterminator="\n")
                w.writerow(["sample", "type", "idat_prefix"])
                for s in ss:
                    w.writerow([s.sample, s.type, Path(s.idat_prefix).as_posix()])

        r.add(Task(f"methylation_{array}", [d / "beta_values.tsv"], cmds=[
            write_sheet,
            [*rscript(script), sheet, d, m["normalization"], m["detection_p"],
             m["max_failed_fraction"], str(m["mask_probes"]).lower(),
             str(m["drop_xy_probes"]).lower(), cfg["seed"], infinium_dir(), anno_lib or ""]]))
