"""Total RNA-seq: HISAT2 -> sort -> gene raw counts (GENCODE gene_id) -> TPM / FPKM."""
from __future__ import annotations

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

from ..reference import Reference
from ..runner import Runner, Task
from ..tools import find
from . import preprocess

STRAND = {"unstranded": "no", "forward": "yes", "reverse": "reverse"}


def add(r: Runner, s, cfg: dict, ref: Reference, out: Path) -> Path:
    t1, t2 = preprocess.add(r, s, cfg, out)
    d = out / "rna" / s.sample
    th, st = cfg["threads"], find("samtools")
    sam = d / f"{s.sample}.sam"
    bam = d / f"{s.sample}.bam"
    reads = ["-1", t1, "-2", t2] if t2 else ["-U", t1]
    # --reorder keeps SAM order equal to input order => thread-independent output.
    r.add(Task(f"hisat2_{s.sample}", [sam], inputs=[p for p in (t1, t2) if p], temp=[sam], cmds=[
        [find("hisat2"), "-p", th, "--reorder", "--seed", cfg["seed"], "--no-unal",
         "--rg-id", s.sample, "--rg", f"SM:{s.sample}", "-x", ref.hisat2_index, *reads,
         "-S", sam, "--summary-file", d / "hisat2.summary.txt"]]))
    r.add(Task(f"rnasort_{s.sample}", [bam], inputs=[sam], cmds=[
        [st, "sort", "-@", th, "-T", d / "tmp", "-o", bam, sam], [st, "index", bam]]))
    counts = d / f"{s.sample}.counts.tsv"
    rc = cfg["rna"]
    r.add(Task(f"counts_{s.sample}", [counts], inputs=[bam], cmds=[
        lambda: count_genes(bam, ref.gtf, counts, rc["strandedness"], rc["min_mapq"], bool(t2))]))
    return counts


def detect_strand(bam: Path, gtf: Path, n: int = 200000) -> str:
    """Infer library strandedness from the first n reads against gene strands."""
    import HTSeq
    genes = HTSeq.GenomicArrayOfSets("auto", stranded=False)
    strand_of = {}
    for f in HTSeq.GFF_Reader(str(gtf)):
        if f.type == "gene":
            genes[f.iv] += f.attr["gene_id"]
            strand_of[f.attr["gene_id"]] = f.iv.strand
    same = opp = 0
    for i, a in enumerate(HTSeq.BAM_Reader(str(bam))):
        if i >= n:
            break
        if not a.aligned or (a.paired_end and a.pe_which != "first"):
            continue
        ids = set()
        for _, v in genes[a.iv].steps():
            ids |= v
        if len(ids) == 1:
            (g,) = ids
            same += strand_of[g] == a.iv.strand
            opp += strand_of[g] != a.iv.strand
    tot = same + opp or 1
    if same / tot > 0.8:
        return "forward"
    if opp / tot > 0.8:
        return "reverse"
    return "unstranded"


def count_genes(bam: Path, gtf: Path, out: Path, strand: str, min_mapq: int, paired: bool) -> None:
    import contextlib, sys
    from HTSeq.scripts import count as htseq_count   # in-process: works inside frozen app
    if strand == "auto":
        strand = detect_strand(bam, gtf)
    raw = out.with_suffix(".htseq.txt")
    argv = ["htseq-count", "-f", "bam", "-r", "pos", "-s", STRAND[strand], "-t", "exon",
            "-i", "gene_id", "-a", str(min_mapq), "-m", "union", "--nonunique", "none",
            str(bam), str(gtf)]
    old_argv = sys.argv
    try:
        sys.argv = argv
        with raw.open("w") as fh, contextlib.redirect_stdout(fh):
            htseq_count.main()
    finally:
        sys.argv = old_argv
    lengths, names, types = gene_info(gtf)
    write_expression(raw, out, lengths, names, types, strand)


def gene_info(gtf: Path):
    """Union-exon length, gene_name and gene_type per gene_id."""
    exons = defaultdict(list)
    names, types = {}, {}
    rx = re.compile(r'(\S+) "([^"]*)"')
    opener = gzip.open if str(gtf).endswith(".gz") else open
    with opener(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            a = dict(rx.findall(f[8]))
            g = a["gene_id"]
            exons[g].append((int(f[3]), int(f[4])))
            names[g], types[g] = a.get("gene_name", g), a.get("gene_type", "")
    lengths = {}
    for g, iv in exons.items():
        iv.sort()
        total, (cs, ce) = 0, iv[0]
        for s, e in iv[1:]:
            if s > ce:
                total += ce - cs + 1
                cs, ce = s, e
            else:
                ce = max(ce, e)
        lengths[g] = total + ce - cs + 1
    return lengths, names, types


def write_expression(raw: Path, out: Path, lengths, names, types, strand: str) -> None:
    counts = {}
    with raw.open() as fh:
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            if not g.startswith("__"):
                counts[g] = int(c)
    rpk = {g: c / (lengths[g] / 1e3) for g, c in counts.items() if lengths.get(g)}
    scale = sum(rpk.values()) / 1e6 or 1
    mapped = sum(counts.values()) / 1e6 or 1
    with out.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene_id", "gene_name", "gene_type", "length", "count", "TPM", "FPKM"])
        for g in sorted(counts):
            L = lengths.get(g, 0)
            tpm = rpk.get(g, 0) / scale
            fpkm = counts[g] / (L / 1e3) / mapped if L else 0
            w.writerow([g, names.get(g, g), types.get(g, ""), L, counts[g], f"{tpm:.4f}", f"{fpkm:.4f}"])
    (out.parent / "strandedness.txt").write_text(strand + "\n")


def merge_matrices(files: list[Path], outdir: Path) -> None:
    """Cohort matrices: counts, TPM, FPKM (genes x samples)."""
    data = {}
    for f in files:
        with f.open() as fh:
            data[f.stem.replace(".counts", "")] = list(csv.DictReader(fh, delimiter="\t"))
    samples = sorted(data)
    genes = [row["gene_id"] for row in data[samples[0]]]
    for col, name in (("count", "raw_counts"), ("TPM", "tpm"), ("FPKM", "fpkm")):
        with (outdir / f"{name}.tsv").open("w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["gene_id", "gene_name", *samples])
            idx = {s: {r["gene_id"]: r for r in data[s]} for s in samples}
            for g in genes:
                first = idx[samples[0]][g]
                w.writerow([g, first["gene_name"], *(idx[s][g][col] for s in samples)])
