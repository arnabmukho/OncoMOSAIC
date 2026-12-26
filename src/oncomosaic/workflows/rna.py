"""Total RNA-seq: HISAT2 -> sort -> featureCounts gene raw counts (GENCODE gene_id) -> TPM / FPKM."""
from __future__ import annotations

import csv
import os
import gzip
import re
from collections import defaultdict
from pathlib import Path

from ..reference import Reference
from ..resources import plan
from ..runner import Pipe, Runner, Task
from ..tools import find
from . import preprocess

FC_STRAND = {"unstranded": "0", "forward": "1", "reverse": "2"}


def add(r: Runner, s, cfg: dict, ref: Reference, out: Path) -> Path:
    t1, t2 = preprocess.add(r, s, cfg, out, compress=False)
    d = out / "rna" / s.sample
    th, st = cfg["threads"], find("samtools")
    bam = d / f"{s.sample}.bam"
    b = plan(cfg)
    if cfg["rna"].get("aligner") == "star":
        from .. import extras
        idx = star_index(r, cfg, ref)
        # STAR streams SAM in input order (thread-independent) into sort (no SAM on disk). Runs natively on Linux
        # and inside OncoMOSAIC's WSL2 image on Windows (same binary => same alignments).
        r.add(Task(f"star_{s.sample}", [bam], inputs=[p for p in (t1, t2) if p] + [idx / "SA"], cmds=[
            Pipe([extras.cmd("STAR", "--runThreadN", th, "--genomeDir", idx, "--readFilesIn", t1,
                             *([t2] if t2 else []), "--outSAMtype", "SAM", "--outStd", "SAM",
                             "--outSAMorder", "PairedKeepInputOrder", "--outSAMattrRGline", f"ID:{s.sample}",
                             f"SM:{s.sample}", "--outSAMunmapped", "None", "--twopassMode", cfg["rna"].get("star_twopass", "Basic"),
                             "--runRNGseed", cfg["seed"], "--outFileNamePrefix", f"{d}/"),
                  [st, "sort", "-@", b.sort_threads, "-m", f"{b.sort_mem_mb}M", "-T", d / "tmp", "-o", bam, "-"]]),
            [st, "index", bam]]))
    else:
        reads = ["-1", t1, "-2", t2] if t2 else ["-U", t1]
        # HISAT2 streams into sort (no SAM on disk). --reorder keeps output order equal to input
        # order => thread-independent; --mm memory-maps the index on low-RAM machines (same result).
        r.add(Task(f"hisat2_{s.sample}", [bam], inputs=[p for p in (t1, t2) if p], cmds=[
            Pipe([[find("hisat2"), "-p", th, *(["--mm"] if b.hisat2_mmap and os.name != "nt" else []), "--reorder", "--seed", cfg["seed"],
                   "--no-unal", "--rg-id", s.sample, "--rg", f"SM:{s.sample}", "-x", ref.hisat2_index, *reads,
                   "--summary-file", d / "hisat2.summary.txt"],
                  [st, "sort", "-@", b.sort_threads, "-m", f"{b.sort_mem_mb}M", "-T", d / "tmp", "-o", bam, "-"]]),
            [st, "index", bam]]))
    counts = d / f"{s.sample}.counts.tsv"
    rc = cfg["rna"]
    r.add(Task(f"counts_{s.sample}", [counts], inputs=[bam], cmds=[
        lambda: count_genes(bam, ref.gtf, counts, rc["strandedness"], rc["min_mapq"], bool(t2), th)]))
    return counts


def _gene_intervals(gtf: Path):
    """chrom -> sorted list of (start, end, strand) for genes (for strandedness inference)."""
    genes: dict[str, list] = defaultdict(list)
    opener = gzip.open if str(gtf).endswith(".gz") else open
    with opener(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) > 6 and f[2] == "gene":
                genes[f[0]].append((int(f[3]), int(f[4]), f[6]))
    for c in genes:
        genes[c].sort()
    return genes


def detect_strand(bam: Path, gtf: Path, n: int = 200000) -> str:
    """Infer library strandedness from read-1 orientation vs. gene strand (unique-gene reads only)."""
    import bisect
    import subprocess
    genes = _gene_intervals(gtf)
    starts = {c: [g[0] for g in v] for c, v in genes.items()}
    maxlen = 2_500_000
    same = opp = seen = 0
    # primary, mapped, MAPQ>=10; skip read 2 of pairs
    p = subprocess.Popen([find("samtools"), "view", "-F", "0x994", "-q", "10", str(bam)],
                         stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 4)
        flag, chrom, pos = int(f[1]), f[2], int(f[3])
        if chrom not in genes:
            continue
        i = bisect.bisect_right(starts[chrom], pos)
        hits = {g[2] for g in genes[chrom][max(0, i - 200):i] if g[1] >= pos and g[0] >= pos - maxlen}
        if len(hits) != 1:
            continue
        read_strand = "-" if flag & 16 else "+"
        if (read_strand == hits.pop()):
            same += 1
        else:
            opp += 1
        seen += 1
        if seen >= n:
            break
    p.kill(); p.wait()
    tot = same + opp or 1
    if same / tot > 0.8:
        return "forward"
    if opp / tot > 0.8:
        return "reverse"
    return "unstranded"


def count_genes(bam: Path, gtf: Path, out: Path, strand: str, min_mapq: int, paired: bool, threads: int = 1) -> None:
    """Gene-level raw counts with featureCounts (exon features, gene_id meta-features, unique reads)."""
    import subprocess
    if strand == "auto":
        strand = detect_strand(bam, gtf)
    fc_out = out.with_suffix(".featureCounts.txt")
    cmd = [find("featureCounts"), "-a", str(gtf), "-F", "GTF", "-t", "exon", "-g", "gene_id",
           "-s", FC_STRAND[strand], "-Q", str(min_mapq), "-T", str(threads), "--tmpDir", str(out.parent),
           "-o", str(fc_out)]
    if paired:
        cmd += ["-p", "--countReadPairs", "-B", "-C"]
    subprocess.run(cmd + [str(bam)], check=True)
    raw = out.with_suffix(".raw.txt")
    with fc_out.open() as fh, raw.open("w") as o:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            f = line.rstrip("\n").split("\t")
            o.write(f"{f[0]}\t{f[-1]}\n")
    lengths, names, types = gene_info(gtf)
    write_expression(raw, out, lengths, names, types, strand)
    raw.unlink()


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


def add_deg(r: Runner, samples: list, cfg: dict, counts: Path, d: Path) -> None:
    """DESeq2 / edgeR / limma-voom between samplesheet groups (condition column, else tumor vs normal)."""
    from importlib import resources
    from ..tools import rscript
    g = cfg["rna"]["deg"]
    design = d / "design.tsv"

    def write_design():
        d.mkdir(parents=True, exist_ok=True)
        with design.open("w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["sample", "group"])
            for s in samples:
                w.writerow([s.sample, s.group])

    script = Path(str(resources.files("oncomosaic.rscripts").joinpath("deg.R")))
    r.add(Task("deg", [d / "SUMMARY.txt"], inputs=[counts], cmds=[
        write_design,
        [*rscript(script), counts, design, d, ",".join(g["methods"]), g["reference_group"], g["fdr"],
         g["min_abs_log2fc"], g["min_count"], g["top_heatmap"], g["no_replicate_bcv"], cfg["seed"]]]))


def star_index(r: Runner, cfg: dict, ref: Reference) -> Path:
    """GRCh38 + GENCODE STAR index, built once on this computer (too large to download: ~30 GB).
    A sparse suffix array (--genomeSAsparseD) is chosen from the RAM budget; alignments are the same,
    only speed differs."""
    from .. import extras
    idx = ref.root / "star" / "GRCh38_gencode"
    if any(t.name == "star_index" for t in r.tasks):
        return idx
    ram = plan(cfg).ram_gb
    sparse = 1 if ram >= 40 else 2 if ram >= 24 else 3
    import gzip, shutil
    fa, gtf = idx / "genome.fa", idx / "genes.gtf"

    def unpack():
        idx.mkdir(parents=True, exist_ok=True)
        for src, dst in ((ref.fasta, fa), (ref.gtf, gtf)):
            op = gzip.open if str(src).endswith(".gz") else open
            with op(src, "rb") as i, open(dst, "wb") as o:
                shutil.copyfileobj(i, o, 1 << 22)

    r.add(Task("star_index", [idx / "SA"], temp=[], cmds=[
        unpack,
        extras.cmd("STAR", "--runMode", "genomeGenerate", "--runThreadN", cfg["threads"], "--genomeDir", idx,
                   "--genomeFastaFiles", fa, "--sjdbGTFfile", gtf, "--sjdbOverhang", cfg["rna"].get("star_overhang", 100),
                   "--genomeSAsparseD", sparse, "--limitGenomeGenerateRAM", int(ram * 0.9 * 2**30),
                   "--outFileNamePrefix", f"{idx}/"),
        lambda: (fa.unlink(missing_ok=True), gtf.unlink(missing_ok=True))]))
    return idx
