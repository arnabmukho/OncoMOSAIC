"""Build the full task graph from a samplesheet."""
from __future__ import annotations

from pathlib import Path

from .reference import Reference
from .runner import Runner, Task
from .samplesheet import DNA_ASSAYS, METH_ASSAYS, Samplesheet
from .workflows import dna, methylation, rna

def build(sheet: Samplesheet, cfg: dict, ref: Reference, out: Path, dry_run: bool = False) -> Runner:
    r = Runner(out, keep_intermediates=cfg["keep_intermediates"], dry_run=dry_run)
    cfg["_assays"] = sorted({x.assay for x in sheet.samples})
    modes = set(cfg["mode"])

    bams = {}
    for s in sheet.by_assay(*DNA_ASSAYS):
        bams[s.sample] = dna.align(r, s, cfg, ref, out)
    if "germline" in modes:
        for s in sheet.by_assay(*DNA_ASSAYS):
            if s.type == "normal" or not any(
                    n.patient == s.patient and n.type == "normal" for n in sheet.by_assay(s.assay)):
                dna.germline(r, s, bams[s.sample], cfg, ref, out)
    mafs = []
    if "somatic" in modes:
        for t, n in sheet.tumor_normal_pairs():
            if n is None and not cfg["dna"]["somatic"]["tumor_only_allowed"]:
                continue
            m = dna.somatic(r, t, bams[t.sample], n, bams[n.sample] if n else None, cfg, ref, out)
            if m:
                mafs.append(m)
    if mafs:
        add_mutation_plots(r, mafs, cfg, out)

    counts = [rna.add(r, s, cfg, ref, out) for s in sheet.by_assay("RNA")]
    if counts:
        mdir = out / "rna" / "matrices"
        r.add(Task("rna_matrices", [mdir / "raw_counts.tsv"], inputs=counts,
                   cmds=[lambda: mdir.mkdir(parents=True, exist_ok=True),
                         lambda: rna.merge_matrices(counts, mdir)]))
        deg = cfg["rna"].get("deg", {})
        rnas = sheet.by_assay("RNA")
        if deg.get("enabled") and len({s.group for s in rnas}) >= 2:
            rna.add_deg(r, rnas, cfg, mdir / "raw_counts.tsv", out / "rna" / "deg")

    meth = sheet.by_assay(*METH_ASSAYS)
    if meth:
        methylation.add(r, meth, cfg, out, anno_lib=ref.root / "methanno" / "library")
    from . import report
    r.add(Task("report", [out / "report.html"], cmds=[lambda: report.build(out, sheet, cfg)]))
    return r


def capture_mb(cfg: dict, assays: set) -> float:
    bed = cfg.get("targets_bed")
    if bed and Path(bed).exists():
        import gzip
        op = gzip.open if str(bed).endswith(".gz") else open
        total = 0
        with op(bed, "rt") as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) >= 3 and f[1].isdigit():
                    total += int(f[2]) - int(f[1])
        return max(total / 1e6, 0.01)
    return 2900.0 if "WGS" in assays else 35.0


def add_mutation_plots(r: Runner, mafs: list, cfg: dict, out: Path) -> None:
    """Cohort MAF + maftools: oncoplot, summary, Ti/Tv, lollipops, VAF, interactions, TMB, TCGA comparison."""
    from importlib import resources
    from . import maf as mafmod
    from .tools import rscript
    d = out / "mutations"
    cohort = d / "cohort.somatic.maf"
    script = Path(str(resources.files("oncomosaic.rscripts").joinpath("mutations.R")))
    mb = capture_mb(cfg, set(cfg.get("_assays", [])))
    r.add(Task("mutation_plots", [d / "SUMMARY.txt"], inputs=mafs, cmds=[
        lambda: mafmod.merge(mafs, cohort),
        [*rscript(script), cohort, d, cfg.get("mutations", {}).get("oncoplot_top", 20), round(mb, 3), cfg["seed"]]]))
