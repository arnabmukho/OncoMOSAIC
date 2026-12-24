"""One-page HTML report of a run (opens in the app's Results page or any browser).

Plain HTML with relative links to the plots in the results folder, so it stays small and also renders
in Qt's lightweight HTML viewer."""
from __future__ import annotations

import csv
import datetime as dt
import gzip
import html
import json
from pathlib import Path

from . import __version__

CSS = """
body{font-family:'Segoe UI',Roboto,Helvetica,Arial,sans-serif;background:#f6f1e7;color:#1b1f2a;margin:0}
.wrap{max-width:1180px;margin:0 auto;padding:28px 34px}
h1{font-family:Georgia,serif;font-weight:500;font-size:30px;margin:0 0 4px}
h2{font-family:Georgia,serif;font-weight:500;font-size:21px;margin:30px 0 10px;padding-bottom:6px;border-bottom:2px solid #e3d9c4}
.sub{color:#6b6455;margin-bottom:18px}
table{border-collapse:collapse;width:100%;margin:8px 0 14px;background:#fffdf8}
th,td{border:1px solid #e6dcc8;padding:6px 9px;text-align:left;font-size:13px}
th{background:#efe6d3}
.card{background:#fffdf8;border:1px solid #e6dcc8;border-radius:12px;padding:14px 18px;margin:10px 0}
.pill{display:inline-block;padding:2px 10px;border-radius:10px;font-size:12px;color:#fff;margin-right:6px}
.dna{background:#3a9bdc}.rna{background:#8f63e8}.meth{background:#e0a526}
img{max-width:100%;border:1px solid #e6dcc8;border-radius:8px;background:#fff;margin:6px 0}
.grid{display:flex;flex-wrap:wrap;gap:14px}.grid a{flex:1 1 360px}
code{background:#efe6d3;padding:1px 5px;border-radius:4px}
"""


def _rel(p: Path, root: Path) -> str:
    return p.relative_to(root).as_posix()


def _table(header, rows):
    out = ["<table><tr>" + "".join(f"<th>{html.escape(str(h))}</th>" for h in header) + "</tr>"]
    for r in rows:
        out.append("<tr>" + "".join(f"<td>{html.escape(str(c))}</td>" for c in r) + "</tr>")
    return "".join(out) + "</table>"


def _imgs(paths, root):
    if not paths:
        return ""
    return "<div class='grid'>" + "".join(
        f"<a href='{_rel(p, root)}'><img src='{_rel(p, root)}' alt='{p.name}'></a>" for p in paths) + "</div>"


def _vcf_count(p: Path) -> tuple[int, int]:
    n = s = 0
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            n += 1
            if f[6] in ("PASS", "."):
                s += 1
    return n, s


def build(out: Path, sheet, cfg: dict) -> Path:
    out = Path(out)
    parts = [f"<html><head><meta charset='utf-8'><title>OncoMOSAIC report</title><style>{CSS}</style></head><body><div class='wrap'>",
             "<h1>OncoMOSAIC analysis report</h1>",
             f"<div class='sub'>Generated {dt.datetime.now():%Y-%m-%d %H:%M} · OncoMOSAIC {__version__} · "
             f"GRCh38 + GENCODE v50 · results folder <code>{html.escape(str(out))}</code></div>"]

    # samples
    pill = lambda a: "dna" if a in ("WES", "WGS", "TARGETED") else "rna" if a == "RNA" else "meth"
    parts.append("<h2>Samples</h2>")
    rows = [[s.sample, s.patient, s.type, s.assay, s.group] for s in sheet.samples]
    parts.append(_table(["Sample", "Patient", "Type", "Assay", "Group"], rows))
    assays = sorted({s.assay for s in sheet.samples})
    parts.append("<div>" + " &nbsp;".join(f"<span class='pill {pill(a)}'>&nbsp;{a}&nbsp;</span>" for a in assays) + "</div>")

    # read QC
    qc = []
    for j in sorted((out / "qc").rglob("*fastp*.json")) if (out / "qc").exists() else []:
        try:
            d = json.loads(j.read_text())
            b, a = d["summary"]["before_filtering"], d["summary"]["after_filtering"]
            qc.append([j.parent.name, f"{b['total_reads']:,}", f"{a['total_reads']:,}",
                       f"{100 * a['q30_rate']:.1f}%", f"{100 * a['gc_content']:.1f}%",
                       f"{100 * d.get('duplication', {}).get('rate', 0):.1f}%"])
        except (KeyError, ValueError):
            continue
    if qc:
        parts.append("<h2>Read quality (fastp)</h2>")
        parts.append(_table(["Sample", "Reads in", "Reads kept", "Q30", "GC", "Duplication"], qc))
        fq = sorted((out / "qc").rglob("*fastqc.html"))
        if fq:
            parts.append("<div class='card'>FastQC reports: " + " · ".join(
                f"<a href='{_rel(p, out)}'>{p.parent.name}/{p.name}</a>" for p in fq) + "</div>")

    # alignment
    al = []
    for f in sorted((out / "alignment").rglob("*.flagstat.txt")) if (out / "alignment").exists() else []:
        lines = f.read_text().splitlines()
        tot = lines[0].split()[0] if lines else "?"
        mapped = next((l for l in lines if " mapped (" in l), "")
        al.append([f.parent.name, tot, mapped.split("(")[1].split(":")[0] if "(" in mapped else ""])
    if al:
        parts.append("<h2>Alignment</h2>")
        parts.append(_table(["Sample", "Reads", "Mapped"], al))

    # variants
    vrows = []
    for v in sorted((out / "variants").rglob("*.vcf.gz")) if (out / "variants").exists() else []:
        if ".annotated." in v.name or "strelka2/" in v.as_posix():
            continue
        try:
            n, s = _vcf_count(v)
        except OSError:
            continue
        vrows.append([v.parent.parent.name, v.parent.name, v.name, f"{n:,}", f"{s:,}"])
    if vrows:
        parts.append("<h2>Variants</h2>")
        parts.append(_table(["Kind", "Sample / pair", "File", "Records", "PASS"], vrows))
    mdir = out / "mutations"
    if mdir.exists():
        parts.append("<h2>Somatic mutations (MAF, maftools)</h2>")
        s = mdir / "SUMMARY.txt"
        if s.exists():
            parts.append("<div class='card'>" + "<br>".join(html.escape(l) for l in s.read_text().splitlines()) + "</div>")
        order = ["oncoplot.png", "maf_summary.png", "titv.png", "vaf.png", "tcga_comparison.png",
                 "somatic_interactions.png", "oncogenic_pathways.png", "druggable_categories.png"]
        imgs = [mdir / n for n in order if (mdir / n).exists()] + sorted(mdir.glob("lollipop_*.png"))
        parts.append(_imgs(imgs, out))
        gs = mdir / "gene_summary.tsv"
        if gs.exists():
            with gs.open() as fh:
                r = list(csv.reader(fh, delimiter="\t"))
            if r:
                parts.append("<b>Most frequently mutated genes</b>" + _table(r[0][:8], [x[:8] for x in r[1:16]]))

    # RNA
    deg = out / "rna" / "deg"
    if (out / "rna" / "matrices").exists():
        parts.append("<h2>Transcriptome</h2>")
        parts.append("<div class='card'>Gene matrices: " + " · ".join(
            f"<a href='{_rel(p, out)}'>{p.name}</a>" for p in sorted((out / "rna" / "matrices").glob("*.tsv"))) + "</div>")
    if deg.exists():
        s = deg / "SUMMARY.txt"
        if s.exists():
            parts.append("<div class='card'><b>Differential expression</b><br>" +
                         "<br>".join(html.escape(l) for l in s.read_text().splitlines()) + "</div>")
        imgs = sorted(deg.glob("*_volcano.png")) + [deg / n for n in ("PCA.png", "top_DEG_heatmap.png",
                                                                       "sample_distance_heatmap.png") if (deg / n).exists()] \
            + sorted(deg.glob("*_MA.png"))
        parts.append(_imgs(imgs, out))

    # methylation
    for m in sorted((out / "methylation").glob("*/summary.txt")) if (out / "methylation").exists() else []:
        parts.append(f"<h2>Methylation: {m.parent.name}</h2><div class='card'>" +
                     "<br>".join(html.escape(l) for l in m.read_text().splitlines()) + "</div>")
        parts.append(_imgs(sorted(m.parent.glob("*.png")), out))

    # settings
    parts.append("<h2>Settings</h2><div class='card'>The full configuration is saved as "
                 "<a href='run_config.json'>run_config.json</a>; every command is in <code>logs/</code>.</div>")
    keyset = [("Somatic callers", ", ".join(cfg["dna"]["somatic"]["callers"])),
              ("Germline callers", ", ".join(cfg["dna"]["germline"].get("callers", ["haplotypecaller"]))),
              ("Annotation", cfg.get("annotation", {}).get("engine", "csq")),
              ("RNA aligner", cfg["rna"].get("aligner", "hisat2")),
              ("DEG methods", ", ".join(cfg["rna"].get("deg", {}).get("methods", []))),
              ("Methylation normalisation", cfg["methylation"]["normalization"]),
              ("Target BED", cfg.get("targets_bed") or "none (whole genome)")]
    parts.append(_table(["Setting", "Value"], keyset))
    parts.append("</div></body></html>")
    f = out / "report.html"
    f.write_text("".join(parts), encoding="utf-8")
    return f
