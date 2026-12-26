"""All-options release test: every pipeline option runs on real data and produces valid outputs.

usage: python options.py <testdata dir> <work dir> [scenario ...]

Each scenario is one `oncomosaic run` (or CLI command) followed by checks on its outputs.
Linux-only scenarios (DeepVariant, Strelka2, VEP, STAR) are skipped on Windows CI, where WSL
cannot run. Writes <work>/options-report.json: pass/fail per scenario plus record checksums of
every VCF / TSV / MAF, so the Linux and Windows runs can be compared file by file.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

DATA, WORK = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
ONLY = set(sys.argv[3:])
LINUX = sys.platform.startswith("linux") or os.environ.get("ONCOMOSAIC_TEST_LINUX_TOOLS") == "1"   # Windows: through WSL
WORK.mkdir(parents=True, exist_ok=True)
CLI = os.environ.get("ONCOMOSAIC_CLI", "oncomosaic").split("|")


# ---------------------------------------------------------------- helpers
def sheet(name: str, rows: list[tuple]) -> Path:
    p = WORK / f"{name}.csv"
    lines = ["sample,patient,type,assay,fastq_1,fastq_2,idat_prefix"]
    for r in rows:
        lines.append(",".join("" if x is None else str(x) for x in r))
    p.write_text("\n".join(lines) + "\n")
    return p


def halves(src: Path, a: Path, b: Path) -> None:
    """Split a FASTQ into its first and second half (records kept whole, bytes and LF endings unchanged)."""
    with gzip.open(src, "rb") as fh:
        recs = fh.read().split(b"\n")
    if recs and recs[-1] == b"":
        recs.pop()
    n = len(recs) // 4
    for path, part in ((a, recs[: (n // 2) * 4]), (b, recs[(n // 2) * 4: n * 4])):
        with gzip.open(path, "wb") as o:
            o.write(b"\n".join(part) + b"\n")


def vcf_ok(p: Path) -> tuple[bool, str]:
    try:
        with gzip.open(p, "rt") as fh:
            head = False
            n = 0
            for line in fh:
                if line.startswith("#CHROM"):
                    head = True
                elif not line.startswith("#"):
                    if len(line.rstrip("\n").split("\t")) < 8:
                        return False, f"short record in {p.name}"
                    n += 1
        return (head, f"{n} records") if head else (False, f"no #CHROM header in {p.name}")
    except Exception as e:                  # truncated / not gzip
        return False, f"{p.name}: {e}"


def rows(p: Path) -> int:
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt") as fh:
        return sum(1 for line in fh if line.strip() and not line.startswith("#"))


def md5_records(p: Path) -> str:
    h = hashlib.md5()
    op = gzip.open if p.suffix == ".gz" else open
    with op(p, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                h.update(line.encode())
    return h.hexdigest()


class Checks:
    def __init__(self, out: Path):
        self.out, self.problems, self.notes = out, [], []

    def files(self, pattern: str, at_least: int = 1, kind: str = "file", min_rows: int = 0):
        hits = sorted(p for p in self.out.rglob(pattern) if "tmp" not in p.relative_to(self.out).parts)
        if len(hits) < at_least:
            self.problems.append(f"expected >= {at_least} x {pattern}, found {len(hits)}")
            return hits
        for h in hits:
            if kind == "vcf":
                ok, msg = vcf_ok(h)
                if not ok:
                    self.problems.append(msg)
            elif kind == "table":
                n = rows(h)
                if n < max(1, min_rows):
                    self.problems.append(f"{h.name}: {n} rows (< {max(1, min_rows)})")
            elif kind == "png" and h.stat().st_size < 2000:
                self.problems.append(f"{h.name}: image too small ({h.stat().st_size} bytes)")
            elif h.stat().st_size == 0:
                self.problems.append(f"{h.name}: empty")
        return hits

    def absent(self, pattern: str, why: str):
        hits = [p for p in self.out.rglob(pattern) if "tmp" not in p.relative_to(self.out).parts]
        if hits:
            self.problems.append(f"{why}: found {hits[0].relative_to(self.out)}")

    def text(self, path: str, must: str):
        p = self.out / path
        if not p.exists() or must not in p.read_text(errors="ignore"):
            self.problems.append(f"{path} does not contain {must!r}")


def run(name: str, args: list, out: Path) -> tuple[int, float]:
    log = WORK / f"{name}.log"
    t0 = time.time()
    with log.open("w") as fh:
        rc = subprocess.run([*CLI, *map(str, args)], stdout=fh, stderr=subprocess.STDOUT).returncode
    if rc:
        print(f"--- {name} failed (exit {rc}); last lines of {log.name}:")
        print("\n".join(log.read_text(errors="ignore").splitlines()[-40:]))
        for f in sorted((out / "logs").glob("*.log"), key=lambda f: f.stat().st_mtime)[-1:] if (out / "logs").exists() else []:
            print(f"--- last task log {f.name}:")
            print("\n".join(f.read_text(errors="ignore").splitlines()[-40:]))
    return rc, time.time() - t0


# ---------------------------------------------------------------- inputs
D = DATA
WES_T = (D / "WES_T_R1.fastq.gz", D / "WES_T_R2.fastq.gz")
WES_N = (D / "WES_N_R1.fastq.gz", D / "WES_N_R2.fastq.gz")
BED = D / "targets_chr22.bed"
EX = WORK / "example"


def meth_rows() -> list[tuple]:
    if not (EX / "samplesheet.csv").exists():
        subprocess.run([*CLI, "example", "--dir", EX], check=True)
    out = []
    for line in (EX / "samplesheet.csv").read_text().splitlines()[1:]:
        f = line.split(",")
        if f[3].upper().startswith(("METH", "450", "EPIC")):
            prefix = f[6] if os.path.isabs(f[6]) else str((EX / f[6]).resolve())
            out.append((f[0], f[1], f[2], f[3], "", "", prefix))
    return out


def rna_reps() -> list[tuple]:
    r = WORK / "rna_reps"
    r.mkdir(exist_ok=True)
    if not (r / "T2_R2.fastq.gz").exists():
        halves(D / "RNA_T_R1.fastq.gz", r / "T1_R1.fastq.gz", r / "T2_R1.fastq.gz")
        halves(D / "RNA_T_R2.fastq.gz", r / "T1_R2.fastq.gz", r / "T2_R2.fastq.gz")
        halves(D / "RNA_N_R1.fastq.gz", r / "N1_R1.fastq.gz", r / "N2_R1.fastq.gz")
    return [("T1_RNA", "P1", "tumor", "RNA", r / "T1_R1.fastq.gz", r / "T1_R2.fastq.gz", ""),
            ("T2_RNA", "P2", "tumor", "RNA", r / "T2_R1.fastq.gz", r / "T2_R2.fastq.gz", ""),
            ("N1_RNA", "P1", "normal", "RNA", r / "N1_R1.fastq.gz", "", ""),
            ("N2_RNA", "P2", "normal", "RNA", r / "N2_R1.fastq.gz", "", "")]


# ---------------------------------------------------------------- scenarios
def s_wgs_nobed(c: Checks, out: Path):
    """WGS assay, no BED (whole-genome intervals), both modes, online annotation, small oncoplot."""
    g = "haplotypecaller,deepvariant" if LINUX else "haplotypecaller"
    sh = sheet("wgs_nobed", [("T_WGS", "P", "tumor", "WGS", *WES_T, ""), ("N_WGS", "P", "normal", "WGS", *WES_N, "")])
    rc = yield [ "run", sh, "-o", out, "--mode", "germline,somatic", "--germline-callers", g,
                 "--somatic-callers", "mutect2,varscan2", "--online-annotation", "--oncoplot-top", "5", "--no-deg"]
    c.files("*.haplotypecaller.vcf.gz", 1, "vcf"); c.files("*.germline.filtered.vcf.gz", 1, "vcf")
    if LINUX:
        c.files("*.deepvariant.vcf.gz", 1, "vcf")
    c.files("*.mutect2.filtered.vcf.gz", 1, "vcf"); c.files("*.varscan2.vcf.gz", 1, "vcf")
    c.files("*.consensus.vcf.gz", 1, "vcf"); c.files("*.annotated.tsv", 3, "table")
    c.files("cohort.somatic.maf", 1); c.files("report.html", 1)
    c.absent("f1r2.tar.gz", "Mutect2 working files should be removed")
    c.absent("dv_tmp", "DeepVariant scratch should be removed")


def s_all_callers(c: Checks, out: Path):
    """Linux: every germline and somatic caller together, Ensembl VEP annotation, with BED."""
    sh = sheet("all_callers", [("T", "P", "tumor", "WES", *WES_T, ""), ("N", "P", "normal", "WES", *WES_N, "")])
    rc = yield ["run", sh, "-o", out, "--bed", BED, "--mode", "germline,somatic",
                "--germline-callers", "haplotypecaller,deepvariant,strelka2",
                "--somatic-callers", "mutect2,varscan2,strelka2", "--annotation-engine", "vep", "--no-deg"]
    for pat in ("*.haplotypecaller.vcf.gz", "*.deepvariant.vcf.gz", "*.strelka2.germline.vcf.gz",
                "*.mutect2.filtered.vcf.gz", "*.varscan2.vcf.gz", "*_vs_N.strelka2.vcf.gz", "*.consensus.vcf.gz"):
        c.files(pat, 1, "vcf")
    c.files("*.annotated.tsv", 7, "table"); c.files("cohort.somatic.maf", 1)
    c.absent("workspace", "Strelka2 workspace should be removed")
    c.absent("dv_tmp", "DeepVariant scratch should be removed")


def s_tumor_only(c: Checks, out: Path):
    """Targeted panel, tumor only, no BQSR, no duplicate marking, no annotation, custom thresholds."""
    sh = sheet("tumor_only", [("T_PANEL", "P", "tumor", "TARGETED", *WES_T, "")])
    rc = yield ["run", sh, "-o", out, "--bed", BED, "--padding", "50", "--mode", "germline,somatic",
                "--tumor-only", "--somatic-callers", "mutect2,varscan2", "--no-bqsr", "--no-markdup",
                "--no-annotation", "--min-vaf", "0.05", "--min-base-quality", "20", "--min-read-length", "50",
                "--no-deg"]
    c.files("*_tumor_only.mutect2.filtered.vcf.gz", 1, "vcf")
    c.files("*.haplotypecaller.vcf.gz", 1, "vcf")
    c.absent("*.annotated.tsv", "--no-annotation still annotated")
    c.absent("*.recal.table", "--no-bqsr still ran BQSR")
    c.absent("markdup.stats.txt", "--no-markdup still marked duplicates")
    c.absent("*.varscan2.vcf.gz", "VarScan2 needs a normal and must be skipped")


def s_rna_reps(c: Checks, out: Path):
    """RNA with replicates: DESeq2, edgeR and limma-voom, reverse strand, custom MAPQ / FDR / LFC."""
    sh = sheet("rna_reps", rna_reps())
    rc = yield ["run", sh, "-o", out, "--deg-methods", "deseq2,edger,limma", "--strandedness", "reverse",
                "--min-mapq", "10", "--fdr", "0.1", "--lfc", "0.5"]
    for m in ("raw_counts", "tpm", "fpkm"):          # full gene matrices, not the filtered DEG tables
        c.files(f"{m}.tsv", 1, "table", 1000)
    for m in ("DESeq2", "edgeR", "limma_voom"):
        c.files(f"{m}_results.tsv", 1, "table", 100); c.files(f"{m}_volcano.png", 1, "png")
    c.files("method_overlap.tsv", 1, "table"); c.files("sample_distance_heatmap.png", 1, "png")
    c.text("rna/deg/SUMMARY.txt", "smallest group: 2")


def s_rna_star(c: Checks, out: Path):
    """Linux: STAR aligner (index built once from GRCh38 + GENCODE), strandedness auto."""
    sh = sheet("rna_star", [("T_RNA", "P", "tumor", "RNA", D / "RNA_T_R1.fastq.gz", D / "RNA_T_R2.fastq.gz", ""),
                            ("N_RNA", "P", "normal", "RNA", D / "RNA_N_R1.fastq.gz", "", "")])
    rc = yield ["run", sh, "-o", out, "--aligner", "star", "--strandedness", "auto", "--deg-methods", "edger"]
    c.files("*.bam", 2); c.files("tpm.tsv", 1, "table", 1000); c.files("edgeR_results.tsv", 1, "table", 100)


def meth(norm: str, extra: list = ()):
    def s(c: Checks, out: Path):
        sh = sheet(f"meth_{norm}", meth_rows())
        rc = yield ["run", sh, "-o", out, "--normalization", norm, *extra]
        c.files("beta_values.tsv", 1, "table", 10000); c.files("m_values.tsv", 1, "table", 10000)
        c.files("sample_qc.tsv", 1, "table")
        summ = next(out.rglob("summary.txt"), None)
        if summ is None or f"normalisation: {norm}" not in summ.read_text():
            c.problems.append(f"summary.txt does not report normalisation {norm}")
        if "--drop-xy" in extra:
            b = next(out.rglob("beta_values.tsv"), None)
            if b and any(l.split("\t")[1] in ("chrX", "chrY") for l in b.read_text().splitlines()[1:]):
                c.problems.append("--drop-xy left chrX/chrY probes")
    s.__doc__ = f"Methylation, {norm} normalisation {' '.join(extra)}".strip()
    return s


def s_cli(c: Checks, out: Path):
    """Command-line tools: validate, dry run, HPC job scripts (Slurm, PBS, SGE)."""
    out.mkdir(parents=True, exist_ok=True)
    sh = sheet("cli", [("T", "P", "tumor", "WES", *WES_T, ""), ("N", "P", "normal", "WES", *WES_N, "")])
    rc = yield ["validate", sh]
    for cmd in (["run", sh, "-o", out / "dry", "--dry-run", "--bed", BED],
                *(["submit", sh, "-o", out / "hpc", "--scheduler", s, "--print", "--threads", "8", "--memory", "32"]
                  for s in ("slurm", "pbs", "sge"))):
        r = subprocess.run([*CLI, *map(str, cmd)], capture_output=True, text=True)
        txt = r.stdout + r.stderr
        if r.returncode:
            c.problems.append(f"{' '.join(map(str, cmd[:1] + cmd[-6:]))}: exit {r.returncode}: {txt[-400:]}")
        elif cmd[0] == "submit" and ("oncomosaic" not in txt or " run " not in txt):
            c.problems.append(f"{cmd[5]} script has no 'oncomosaic run' line")
        elif cmd[0] == "run" and "bwa" not in txt and "plan" not in txt:
            c.problems.append("dry run printed no plan")


SCENARIOS = [
    ("wgs_nobed", s_wgs_nobed, False), ("all_callers", s_all_callers, True), ("tumor_only", s_tumor_only, False),
    ("rna_reps", s_rna_reps, False), ("rna_star", s_rna_star, True),
    ("meth_noob", meth("noob"), False), ("meth_funnorm", meth("funnorm"), False),
    ("meth_quantile", meth("quantile"), False), ("meth_swan", meth("swan"), False),
    ("meth_options", meth("noob", ["--drop-xy", "--no-probe-masks", "--detection-p", "0.05"]), False),
    ("cli", s_cli, False),
]

# ---------------------------------------------------------------- main
report = {"platform": sys.platform, "scenarios": {}, "checksums": {}}
failed = []
for name, fn, linux_only in SCENARIOS:
    if ONLY and name not in ONLY:
        continue
    if linux_only and not LINUX:
        report["scenarios"][name] = {"status": "skipped (Linux / WSL only)"}
        continue
    out = WORK / name
    c = Checks(out)
    gen = fn(c, out)
    args = next(gen)
    rc, secs = run(name, args, out)
    if rc:
        c.problems.insert(0, f"command failed with exit {rc} (see {name}.log)")
    try:
        gen.send(rc)
    except StopIteration:
        pass
    status = "PASS" if not c.problems else "FAIL"
    report["scenarios"][name] = {"status": status, "minutes": round(secs / 60, 1), "doc": fn.__doc__,
                                 "problems": c.problems}
    print(f"{status:5} {name:15} {secs / 60:5.1f} min  {fn.__doc__}")
    for p in c.problems:
        print(f"        - {p}")
    if c.problems:
        failed.append(name)
    for p in sorted(list(out.rglob("*.vcf.gz")) + list(out.rglob("*.tsv")) + list(out.rglob("*.maf"))):
        rel = p.relative_to(WORK)
        if "tmp" in rel.parts or "logs" in rel.parts or "work" in rel.parts:
            continue
        report["checksums"][rel.as_posix()] = md5_records(p)

(WORK / "options-report.json").write_text(json.dumps(report, indent=1))
print(f"\n{len(failed)} scenario(s) failed: {', '.join(failed)}" if failed else "\nall scenarios passed")
sys.exit(1 if failed else 0)
