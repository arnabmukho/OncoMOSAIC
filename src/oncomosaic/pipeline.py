"""Build the full task graph from a samplesheet."""
from __future__ import annotations

from pathlib import Path

from .reference import Reference
from .runner import Runner, Task
from .samplesheet import DNA_ASSAYS, METH_ASSAYS, Samplesheet
from .workflows import dna, methylation, rna

def build(sheet: Samplesheet, cfg: dict, ref: Reference, out: Path, dry_run: bool = False) -> Runner:
    r = Runner(out, keep_intermediates=cfg["keep_intermediates"], dry_run=dry_run)
    modes = set(cfg["mode"])

    bams = {}
    for s in sheet.by_assay(*DNA_ASSAYS):
        bams[s.sample] = dna.align(r, s, cfg, ref, out)
    if "germline" in modes:
        for s in sheet.by_assay(*DNA_ASSAYS):
            if s.type == "normal" or not any(
                    n.patient == s.patient and n.type == "normal" for n in sheet.by_assay(s.assay)):
                dna.germline(r, s, bams[s.sample], cfg, ref, out)
    if "somatic" in modes:
        for t, n in sheet.tumor_normal_pairs():
            if n is None and not cfg["dna"]["somatic"]["tumor_only_allowed"]:
                continue
            dna.somatic(r, t, bams[t.sample], n, bams[n.sample] if n else None, cfg, ref, out)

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
    return r
