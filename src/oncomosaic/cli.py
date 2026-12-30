"""Command-line interface."""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
from pathlib import Path

from . import resources, runtime, __version__, pipeline, samplesheet
from .config import data_home, explicit_home, free_space_gb, home_for, load_config, use_scratch
from .reference import Reference


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="oncomosaic", description="Unified multi-omics cancer analysis")
    ap.add_argument("--version", action="version", version=__version__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    run = sub.add_parser("run", help="run the pipeline on a samplesheet")
    _run_args(run)
    sm = sub.add_parser("submit", help="write a SLURM / PBS / SGE job script for 'run' and submit it")
    _run_args(sm)
    sm.add_argument("--scheduler", choices=["slurm", "pbs", "sge"], default="slurm")
    sm.add_argument("--partition"); sm.add_argument("--queue"); sm.add_argument("--account")
    sm.add_argument("--time", default="24:00:00", help="wall time HH:MM:SS")
    sm.add_argument("--job-name"); sm.add_argument("--extra", help="extra scheduler directive text")
    sm.add_argument("--print", action="store_true", help="write and show the script, do not submit")
    sub.add_parser("examples", help="show example commands for every analysis")
    sub.add_parser("options", help="list every option with its default value")

    sub.add_parser("check", help="verify the bundled tools run on this computer")
    val = sub.add_parser("validate", help="check a samplesheet")
    val.add_argument("samplesheet")

    ex = sub.add_parser("example", help="copy the bundled example data (tumor/normal WES, RNA-seq, 450K) to a folder")
    ex.add_argument("--dir", help="destination (default: ./OncoMOSAIC_example in the current folder)")

    st = sub.add_parser("setup", help="download the analysis engines now (otherwise done on first use)")
    st.add_argument("--engines", default=None, help="java (GATK/VarScan/FastQC), rmeth (R: minfi, DESeq2, edgeR)")
    st.add_argument("--all", action="store_true", help="also download all GRCh38/GENCODE reference packs now")
    st.add_argument("--data-dir", help="save this folder as the place for reference data, engines and Linux tools "
                                       "(e.g. a large data drive); used by every later run")
    st.add_argument("--wsl", action="store_true", help="Windows: enable WSL2 and prepare the Linux-only tools "
                                                       "(STAR, Strelka2, DeepVariant, VEP)")

    ref = sub.add_parser("reference", help="install the GRCh38 + GENCODE reference bundle")
    ref.add_argument("--dir", help="reference folder (default: <data folder>/reference)")
    ref.add_argument("--packs", default="core,bwa,hisat2,knownsites")

    if not argv and len(sys.argv) == 1:
        print(QUICKSTART); return 0
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

    if a.cmd == "examples":
        from .hpc import EXAMPLES
        print(EXAMPLES); return 0
    if a.cmd == "options":
        from .hpc import print_options
        print_options(load_config()); return 0
    if a.cmd == "submit":
        from .hpc import submit
        return submit(a.scheduler, a, _forward(argv if argv is not None else sys.argv[1:]))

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
        if a.data_dir:
            from . import settings
            d = Path(a.data_dir).resolve(); d.mkdir(parents=True, exist_ok=True)
            settings.put("data_dir", str(d))
            logging.info("data folder saved: %s (reference, engines and Linux tools go here)", d)
            if not (a.wsl or a.all or a.engines):
                return 0
        if a.wsl:
            from . import extras
            try:
                where = extras.ensure()
            except RuntimeError as e:
                logging.error("%s", e)
                return 3
            logging.info("Linux-only tools ready in %s", where)
            if a.all:
                logging.info("%s", extras.ensure_deepvariant())
            return 0
        runtime.ensure([e.strip() for e in (a.engines or "java,rmeth").split(",") if e.strip()])
        logging.info("analysis engines ready in %s", runtime.root())
        if a.all:
            Reference(load_config()).install(["core", "bwa", "hisat2", "knownsites"])
        return 0

    if a.cmd == "reference":
        cfg = load_config()
        Reference(cfg, a.dir).install(a.packs.split(","))
        return 0

    cfg = load_config(a.config)
    try:
        apply_flags(cfg, a)
    except KeyError as e:
        logging.error("%s", e.args[0]); return 2
    sheet = samplesheet.load(a.samplesheet, check_files=not a.dry_run)
    if a.dry_run:
        os.environ["ONCOMOSAIC_DRY_RUN"] = "1"      # tools not downloaded yet are printed by name
    out = Path(a.outdir).resolve()
    if a.data_dir:
        os.environ["ONCOMOSAIC_HOME"] = str(Path(a.data_dir).resolve())
    elif not explicit_home():
        os.environ["ONCOMOSAIC_HOME"] = str(home_for(out))
    logging.info("data folder (reference, engines, Linux tools): %s", data_home())
    tmp = Path(a.tmp).resolve() if a.tmp else out / "tmp"
    use_scratch(tmp)                      # every temporary file stays with the results, not on C: or /tmp
    logging.info("temporary files: %s", tmp)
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
        from . import extras
        if extras.wanted(cfg, assays):
            logging.info("Linux-only tools selected (STAR / Strelka2 / DeepVariant / VEP): preparing the extras engine")
            try:
                logging.info("Linux tools: %s", extras.ensure())
            except RuntimeError as e:          # WSL2 refused or restart pending: clear message, no traceback
                logging.error("%s", e)
                return 3
        if extras.dv_wanted(cfg, assays):
            try:
                logging.info("%s", extras.ensure_deepvariant())
            except RuntimeError as e:
                logging.error("%s", e)
                return 3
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
    if not a.dry_run:                     # a preview must not overwrite the settings of the last real run
        (out / "run_config.json").write_text(json.dumps(cfg, indent=2, default=str))
    pipeline.build(sheet, cfg, reference, out, dry_run=a.dry_run).run()
    if not a.dry_run and not a.tmp:          # our own scratch folder: leave nothing behind after a good run
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)
    logging.info("preview finished: nothing was run or written" if a.dry_run else "finished: %s", *([] if a.dry_run else [out]))
    return 0


QUICKSTART = """OncoMOSAIC - multi-omics cancer analysis (WES/WGS/panels, RNA-seq, 450K/EPIC)

  oncomosaic examples        example commands for every analysis
  oncomosaic options         every option and its default
  oncomosaic example         copy the bundled example data set
  oncomosaic run sheet.csv -o results
  oncomosaic submit sheet.csv -o results --scheduler slurm      (HPC)
  oncomosaic <command> -h    help for one command"""

CSV = lambda v: [x.strip() for x in v.split(",") if x.strip()]


def _run_args(p):
    p.add_argument("samplesheet")
    p.add_argument("-o", "--outdir", default="results")
    p.add_argument("-c", "--config", help="YAML file overriding defaults")
    p.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                   help="set any option, e.g. --set dna.somatic.min_vaf=0.02 (see 'oncomosaic options')")
    g = p.add_argument_group("resources")
    g.add_argument("--threads", type=int); g.add_argument("--memory", type=int, help="max memory in GB")
    g.add_argument("--tmp", help="temporary folder (e.g. node-local /scratch)")
    g.add_argument("--data-dir", help="folder for reference data, engines and Linux tools (default: the saved folder, "
                                      "else the same drive as the results)")
    g.add_argument("--reference", help="reference bundle directory (default <data folder>/reference)")
    g.add_argument("--keep-intermediates", action="store_true")
    g.add_argument("--dry-run", action="store_true", help="print commands without running")
    g.add_argument("--ignore-disk-check", dest="ignore_disk", action="store_true")
    d = p.add_argument_group("DNA: WES / WGS / panels")
    d.add_argument("--mode", help="germline, somatic or germline,somatic")
    d.add_argument("--bed", help="target BED for WES/targeted panels")
    d.add_argument("--padding", type=int, help="bp added around each target")
    d.add_argument("--somatic-callers", help="comma list: mutect2,varscan2,strelka2")
    d.add_argument("--germline-callers", help="comma list: haplotypecaller,deepvariant,strelka2")
    d.add_argument("--annotation-engine", choices=["csq", "vep"], help="csq (built in) or vep (Linux / WSL2)")
    d.add_argument("--oncoplot-top", type=int, help="genes in the cohort oncoplot")
    d.add_argument("--min-vaf", type=float); d.add_argument("--tumor-only", action="store_true")
    d.add_argument("--no-bqsr", action="store_true"); d.add_argument("--no-markdup", action="store_true")
    d.add_argument("--no-annotation", action="store_true")
    d.add_argument("--online-annotation", action="store_true", help="enrich variants via MyVariant.info")
    r = p.add_argument_group("RNA-seq")
    r.add_argument("--aligner", choices=["hisat2", "star"], help="RNA aligner (star: Linux / WSL2, 32 GB RAM)")
    r.add_argument("--strandedness", choices=["auto", "unstranded", "forward", "reverse"])
    r.add_argument("--min-mapq", type=int)
    r.add_argument("--deg-methods", help="comma list: deseq2,edger,limma")
    r.add_argument("--deg-reference", help="baseline group (default normal)")
    r.add_argument("--fdr", type=float); r.add_argument("--lfc", type=float, help="minimum |log2 fold change|")
    r.add_argument("--no-deg", action="store_true")
    m = p.add_argument_group("Methylation")
    m.add_argument("--normalization", choices=["noob", "funnorm", "quantile", "swan"])
    m.add_argument("--detection-p", type=float); m.add_argument("--drop-xy", action="store_true")
    m.add_argument("--no-probe-masks", action="store_true")
    q = p.add_argument_group("Read preprocessing")
    q.add_argument("--min-base-quality", type=int); q.add_argument("--min-read-length", type=int)


def apply_flags(cfg: dict, a) -> None:
    from .config import set_path
    def put(k, v):
        if v is not None and v is not False:
            node = cfg
            *path, last = k.split(".")
            for x in path:
                node = node[x]
            node[last] = v
    put("mode", CSV(a.mode) if a.mode else None)
    put("targets_bed", str(Path(a.bed).resolve()) if a.bed else None)
    put("interval_padding", a.padding); put("threads", a.threads); put("max_memory_gb", a.memory)
    put("keep_intermediates", a.keep_intermediates or None)
    put("dna.somatic.callers", CSV(a.somatic_callers) if a.somatic_callers else None)
    put("dna.somatic.min_vaf", a.min_vaf); put("dna.somatic.tumor_only_allowed", True if a.tumor_only else None)
    put("dna.germline.callers", CSV(a.germline_callers) if a.germline_callers else None)
    put("annotation.engine", a.annotation_engine); put("mutations.oncoplot_top", a.oncoplot_top)
    put("rna.aligner", a.aligner)
    if a.no_bqsr: cfg["dna"]["bqsr"] = False
    if a.no_markdup: cfg["dna"]["mark_duplicates"] = False
    if a.no_annotation: cfg["annotation"]["enabled"] = False
    if a.online_annotation: cfg["annotation"]["online"] = True
    put("rna.strandedness", a.strandedness); put("rna.min_mapq", a.min_mapq)
    put("rna.deg.methods", CSV(a.deg_methods) if a.deg_methods else None)
    put("rna.deg.reference_group", a.deg_reference); put("rna.deg.fdr", a.fdr); put("rna.deg.min_abs_log2fc", a.lfc)
    if a.no_deg: cfg["rna"]["deg"]["enabled"] = False
    put("methylation.normalization", a.normalization); put("methylation.detection_p", a.detection_p)
    if a.drop_xy: cfg["methylation"]["drop_xy_probes"] = True
    if a.no_probe_masks: cfg["methylation"]["mask_probes"] = False
    put("qc.fastp.qualified_quality_phred", a.min_base_quality); put("qc.fastp.length_required", a.min_read_length)
    for kv in a.set:
        k, _, v = kv.partition("=")
        set_path(cfg, k.strip(), v)


_SUBMIT_ONLY = {"--scheduler", "--partition", "--queue", "--account", "--time", "--job-name", "--extra"}


def _forward(argv: list[str]) -> list[str]:
    """Arguments of 'submit' minus the scheduler-only ones -> arguments for 'run' inside the job."""
    out, skip, absnext = [], False, False
    for x in argv[1:]:
        if skip:
            skip = False; continue
        if absnext:
            out.append(str(Path(x).resolve())); absnext = False; continue
        if x in ("-o", "--outdir", "--tmp", "--reference", "--data-dir", "--bed", "-c", "--config"):
            out.append(x); absnext = True; continue
        k = x.split("=", 1)[0]
        if k in _SUBMIT_ONLY:
            skip = "=" not in x; continue
        if x == "--print" or k in ("--threads", "--memory"):
            if k in ("--threads", "--memory") and "=" not in x: skip = True
            continue
        out.append(str(Path(x).resolve()) if Path(x).suffix.lower() in (".csv", ".tsv", ".bed", ".yaml", ".yml")
                   and Path(x).exists() else x)
    return out


if __name__ == "__main__":
    sys.exit(main())
