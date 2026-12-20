"""Command-line interface."""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path

from . import resources, runtime, __version__, pipeline, samplesheet
from .config import free_space_gb, load_config
from .reference import Reference


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="oncomosaic", description="Unified multi-omics cancer analysis")
    ap.add_argument("--version", action="version", version=__version__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    run = sub.add_parser("run", help="run the pipeline on a samplesheet")
    run.add_argument("samplesheet")
    run.add_argument("-o", "--outdir", default="results")
    run.add_argument("-c", "--config", help="YAML file overriding defaults")
    run.add_argument("--mode", help="germline, somatic or germline,somatic")
    run.add_argument("--bed", help="target BED for WES/targeted panels")
    run.add_argument("--threads", type=int)
    run.add_argument("--memory", type=int, help="max memory in GB")
    run.add_argument("--reference", help="reference bundle directory")
    run.add_argument("--online-annotation", action="store_true", help="enrich variants via MyVariant.info")
    run.add_argument("--keep-intermediates", action="store_true")
    run.add_argument("--dry-run", action="store_true", help="print commands without running")
    run.add_argument("--ignore-disk-check", dest="ignore_disk", action="store_true",
                     help="start even if the free-space estimate says the disk is too small")

    sub.add_parser("check", help="verify the bundled tools run on this computer")
    val = sub.add_parser("validate", help="check a samplesheet")
    val.add_argument("samplesheet")

    ex = sub.add_parser("example", help="copy the bundled example data (tumor/normal WES, RNA-seq, 450K) to a folder")
    ex.add_argument("--dir", help="destination (default: ~/OncoMOSAIC_example)")

    st = sub.add_parser("setup", help="download the analysis engines now (otherwise done on first use)")
    st.add_argument("--engines", default="java,rmeth", help="java (GATK/VarScan/FastQC), rmeth (R + minfi)")

    ref = sub.add_parser("reference", help="install the GRCh38 + GENCODE reference bundle")
    ref.add_argument("--dir")
    ref.add_argument("--packs", default="core,bwa,hisat2,knownsites")

    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

    if a.cmd == "check":
        from .selfcheck import run_checks
        return run_checks()

    if a.cmd == "validate":
        sheet = samplesheet.load(a.samplesheet)
        print(f"OK: {len(sheet.samples)} samples, {len(sheet.tumor_normal_pairs())} tumor(s) for somatic")
        return 0

    if a.cmd == "example":
        from . import example
        sheet = example.prepare(Path(a.dir) if a.dir else None)
        d = sheet.parent
        print(f"Example data ready in {d}\n  samplesheet: {sheet}\n  targets:     {d / 'targets.bed'}\n"
              f"Run it with:\n  oncomosaic run \"{sheet}\" --bed \"{d / 'targets.bed'}\" -o \"{d / 'results'}\"")
        return 0

    if a.cmd == "setup":
        runtime.ensure([e.strip() for e in a.engines.split(",") if e.strip()])
        logging.info("analysis engines ready in %s", runtime.root())
        return 0

    if a.cmd == "reference":
        cfg = load_config()
        Reference(cfg, a.dir).install(a.packs.split(","))
        return 0

    over = {}
    if a.mode: over["mode"] = a.mode
    if a.bed: over["targets_bed"] = str(Path(a.bed).resolve())
    if a.threads: over["threads"] = a.threads
    if a.memory: over["max_memory_gb"] = a.memory
    if a.keep_intermediates: over["keep_intermediates"] = True
    if a.online_annotation: over["annotation"] = {"online": True}
    cfg = load_config(a.config, over)
    sheet = samplesheet.load(a.samplesheet, check_files=not a.dry_run)
    out = Path(a.outdir).resolve()
    reference = Reference(cfg, a.reference)
    budget = resources.plan(cfg)
    logging.info("resources: %s", budget.describe())
    assays = {x.assay for x in sheet.samples}
    if assays & {"WES", "WGS", "TARGETED"} and budget.ram_gb < resources.BWA_INDEX_GB + resources.OS_RESERVE_GB:
        logging.warning("only %.1f GB RAM for DNA alignment; the GRCh38 index needs %.1f GB. The run will "
                        "continue but the OS will page to disk and alignment will be much slower.",
                        budget.ram_gb, resources.BWA_INDEX_GB + resources.OS_RESERVE_GB)
    if not a.dry_run:
        runtime.ensure(runtime.needed(assays, any(x.fastq_1 for x in sheet.samples)))
        need, have = resources.check_disk(sheet, out)
        logging.info("disk: peak need %.0f GB, free %.0f GB", need, have)
        if have < need and not a.ignore_disk:
            logging.error("not enough free disk at %s (need about %.0f GB, have %.0f GB). Free space, choose "
                          "another results folder, or pass --ignore-disk-check.", out, need, have)
            return 2
        bed = cfg.get("targets_bed")
        packs = reference.packs_for(assays, whole_genome_known_sites=not bed,
                                    funnorm=cfg["methylation"]["normalization"] in ("funnorm", "quantile"))
        reference.install(packs)
        if bed and assays & {"WES", "WGS", "TARGETED"}:
            reference.prepare_known_sites(Path(bed), out / "work", padding=max(1000, cfg["interval_padding"]))
    os.environ["ONCOMOSAIC_TMP"] = str(out / "tmp")
    (out / "tmp").mkdir(parents=True, exist_ok=True)
    (out / "run_config.json").write_text(json.dumps(cfg, indent=2, default=str))
    pipeline.build(sheet, cfg, reference, out, dry_run=a.dry_run).run()
    logging.info("finished: %s", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
