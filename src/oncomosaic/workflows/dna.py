"""WES / WGS / targeted: BWA-MEM -> sort -> markdup -> BQSR -> germline & somatic calling."""
from __future__ import annotations

import logging
from pathlib import Path

from ..reference import Reference
from ..runner import Pipe, Runner, Task
from ..resources import plan
from ..tools import find, java_jar, sort_tmp
from . import preprocess
from .. import annotate, vcfutil


def gatk(cfg: dict, *args) -> list:
    mem = plan(cfg).java_heap_gb
    jar = java_jar("gatk-package-local.jar")
    return [jar[0], f"-Xmx{mem}g", *jar[1:], *args]      # temp: -Djava.io.tmpdir (GATK and Picard default)

log = logging.getLogger(__name__)


def _rm(*paths) -> None:
    for p in paths:
        Path(p).unlink(missing_ok=True)


def intervals(cfg: dict) -> list:
    bed = cfg.get("targets_bed")
    return ["-L", bed, "-ip", cfg["interval_padding"]] if bed else []


def align(r: Runner, s, cfg: dict, ref: Reference, out: Path) -> Path:
    t1, t2 = preprocess.add(r, s, cfg, out)
    adir = out / "alignment" / s.sample
    th = cfg["threads"]
    b = plan(cfg)
    rg = f"@RG\\tID:{s.sample}\\tSM:{s.sample}\\tPL:ILLUMINA\\tLB:{s.sample}"
    srt = adir / f"{s.sample}.sorted.bam"
    md = adir / f"{s.sample}.markdup.bam"
    st = find("samtools")
    # bwa -> fixmate -> sort as one stream: no SAM / unsorted BAM is written to disk
    # (for 30x WGS that intermediate alone would be >300 GB). -K fixes the batch size, so
    # output is byte-identical regardless of thread count or platform.
    bwa = [find("bwa"), "mem", "-t", b.align_threads, "-K", cfg["dna"]["bwa_batch_size"], "-Y", "-R", rg,
           ref.bwa_index, t1] + ([t2] if t2 else [])
    dedup, bqsr = cfg["dna"].get("mark_duplicates", True), cfg["dna"]["bqsr"]
    # only intermediate BAMs are temporary; the last one in the chain is the sample's result
    r.add(Task(f"bwa_{s.sample}", [srt], inputs=[t1] + ([t2] if t2 else []),
               temp=[srt] if (dedup or bqsr) else [], cmds=[
        Pipe([bwa,
              [st, "fixmate", "-m", "-u", "-", "-"],
              [st, "sort", "-@", b.sort_threads, "-m", f"{b.sort_mem_mb}M", "-T", adir / "tmp",
               "-o", srt, "-"]]),
        *([] if dedup else [[st, "index", srt]])]))
    if dedup:
        r.add(Task(f"markdup_{s.sample}", [md], inputs=[srt], temp=[md] if bqsr else [], cmds=[
            [st, "markdup", "-@", th, "-s", "-f", adir / "markdup.stats.txt", srt, md],
            [st, "index", md]]))
    else:
        md = srt                                  # --no-markdup: the sorted BAM goes straight on
    if not bqsr:
        return md
    table = adir / f"{s.sample}.recal.table"
    final = adir / f"{s.sample}.bam"
    r.add(Task(f"bqsr_{s.sample}", [final], inputs=[md], cmds=[
        gatk(cfg, "BaseRecalibrator", "-I", md, "-R", ref.fasta, "-O", table,
             "--known-sites", ref.known("dbsnp"), "--known-sites", ref.known("mills"),
             "--known-sites", ref.known("known_indels"), *intervals(cfg)),
        gatk(cfg, "ApplyBQSR", "-I", md, "-R", ref.fasta, "--bqsr-recal-file", table,
             "-O", final, "--create-output-bam-index", "true"),
        [st, "flagstat", "-@", th, final]],
        stdout=adir / f"{s.sample}.flagstat.txt"))
    return final


def germline(r: Runner, s, bam: Path, cfg: dict, ref: Reference, out: Path) -> None:
    callers = cfg["dna"]["germline"].get("callers") or ["haplotypecaller"]
    if "deepvariant" in callers:
        deepvariant(r, s, bam, cfg, ref, out)
    if "strelka2" in callers:
        strelka_germline(r, s, bam, cfg, ref, out)
    if "haplotypecaller" not in callers:
        return
    d = out / "variants" / "germline" / s.sample
    raw = d / f"{s.sample}.haplotypecaller.vcf.gz"
    filt = d / f"{s.sample}.germline.filtered.vcf.gz"
    # Java pair-HMM + single thread: identical calls on every CPU/OS.
    r.add(Task(f"haplotypecaller_{s.sample}", [raw], inputs=[bam], cmds=[
        gatk(cfg, "HaplotypeCaller", "-R", ref.fasta, "-I", bam, "-O", raw,
             "--dbsnp", ref.known("dbsnp"), "--pair-hmm-implementation", "LOGLESS_CACHING",
             "--smith-waterman", "JAVA", *intervals(cfg))]))
    snp, ind = d / "snp.vcf.gz", d / "indel.vcf.gz"
    r.add(Task(f"germline_filter_{s.sample}", [filt], inputs=[raw], temp=[snp, ind], cmds=[
        gatk(cfg, "SelectVariants", "-V", raw, "-select-type", "SNP", "-O", snp),
        gatk(cfg, "SelectVariants", "-V", raw, "-select-type", "INDEL", "-O", ind),
        gatk(cfg, "VariantFiltration", "-V", snp, "-O", d / "snp.f.vcf.gz",
             "--filter-name", "QD2", "--filter-expression", "QD < 2.0",
             "--filter-name", "FS60", "--filter-expression", "FS > 60.0",
             "--filter-name", "MQ40", "--filter-expression", "MQ < 40.0",
             "--filter-name", "SOR3", "--filter-expression", "SOR > 3.0",
             "--filter-name", "MQRS", "--filter-expression", "MQRankSum < -12.5",
             "--filter-name", "RPRS", "--filter-expression", "ReadPosRankSum < -8.0"),
        gatk(cfg, "VariantFiltration", "-V", ind, "-O", d / "indel.f.vcf.gz",
             "--filter-name", "QD2", "--filter-expression", "QD < 2.0",
             "--filter-name", "FS200", "--filter-expression", "FS > 200.0",
             "--filter-name", "RPRS", "--filter-expression", "ReadPosRankSum < -20.0"),
        gatk(cfg, "MergeVcfs", "-I", d / "snp.f.vcf.gz", "-I", d / "indel.f.vcf.gz", "-O", filt)]))
    add_annotation(r, filt, cfg, ref, out)


def somatic(r: Runner, t, tbam: Path, n, nbam: Path | None, cfg: dict, ref: Reference, out: Path) -> Path | None:
    pid = f"{t.sample}_vs_{n.sample}" if n else f"{t.sample}_tumor_only"
    d = out / "variants" / "somatic" / pid
    sc = cfg["dna"]["somatic"]
    callers = sc["callers"]
    produced = []
    if "mutect2" in callers:
        raw, f1r2 = d / "mutect2.raw.vcf.gz", d / "f1r2.tar.gz"
        m2 = gatk(cfg, "Mutect2", "-R", ref.fasta, "-I", tbam, "-O", raw,
                  "--germline-resource", ref.known("gnomad"), "--panel-of-normals", ref.known("pon"),
                  "--f1r2-tar-gz", f1r2, "--pair-hmm-implementation", "LOGLESS_CACHING",
                  "--smith-waterman", "JAVA", *intervals(cfg))
        if nbam:
            m2 += ["-I", nbam, "-normal", n.sample]
        pile_t = d / "tumor.pileups.table"
        cont = [gatk(cfg, "GetPileupSummaries", "-I", tbam, "-V", ref.known("common_biallelic"),
                     "-L", cfg.get("targets_bed") or ref.known("common_biallelic"), "-O", pile_t)]
        cc = ["CalculateContamination", "-I", pile_t, "-O", d / "contamination.table",
              "--tumor-segmentation", d / "segments.table"]
        if nbam:
            pile_n = d / "normal.pileups.table"
            cont.append(gatk(cfg, "GetPileupSummaries", "-I", nbam, "-V", ref.known("common_biallelic"),
                             "-L", cfg.get("targets_bed") or ref.known("common_biallelic"), "-O", pile_n))
            cc += ["-matched", pile_n]
        final = d / f"{pid}.mutect2.filtered.vcf.gz"
        r.add(Task(f"mutect2_{pid}", [final], inputs=[tbam] + ([nbam] if nbam else []), cmds=[
            m2,
            gatk(cfg, "LearnReadOrientationModel", "-I", f1r2, "-O", d / "orientation.tar.gz"),
            *cont, gatk(cfg, *cc),
            gatk(cfg, "FilterMutectCalls", "-R", ref.fasta, "-V", raw, "-O", final,
                 "--contamination-table", d / "contamination.table",
                 "--tumor-segmentation", d / "segments.table",
                 "--ob-priors", d / "orientation.tar.gz"),
            *([] if cfg.get("keep_intermediates") else [lambda: _rm(
                f1r2, d / "orientation.tar.gz", pile_t, d / "normal.pileups.table",
                raw, Path(f"{raw}.tbi"), Path(f"{raw}.stats"))])]))
        produced.append(final)
    if not nbam and set(callers) & {"varscan2", "strelka2"}:
        log.warning("%s: no matched normal, so only Mutect2 runs (VarScan2 and Strelka2 need a normal)", t.sample)
    if "varscan2" in callers and nbam:
        vs = java_jar("VarScan.jar")
        st = find("samtools")
        mp = d / "normal_tumor.mpileup"
        reg = ["-l", cfg["targets_bed"]] if cfg.get("targets_bed") else []
        base = d / "varscan"
        final = d / f"{pid}.varscan2.vcf.gz"
        r.add(Task(f"varscan2_{pid}", [final], inputs=[tbam, nbam], temp=[mp], cmds=[
            [st, "mpileup", "-B", "-q", "20", "-Q", "20", "-f", ref.fasta, *reg, "-o", mp, nbam, tbam],
            [*vs, "somatic", mp, base, "--mpileup", "1", "--output-vcf", "1",
             "--min-coverage-normal", sc["min_depth_normal"], "--min-coverage-tumor", sc["min_depth_tumor"],
             "--min-var-freq", sc["min_vaf"], "--strand-filter", "1"],
            lambda b=base, f=final: vcfutil.merge_varscan(b, f)]))
        produced.append(final)
    if "strelka2" in callers and nbam:
        produced.append(strelka_somatic(r, pid, tbam, nbam, cfg, ref, d))
    for v in produced:
        add_annotation(r, v, cfg, ref, out)
    primary = produced[0] if produced else None
    if len(produced) >= 2:
        cons = d / f"{pid}.consensus.vcf.gz"
        r.add(Task(f"consensus_{pid}", [cons], inputs=produced, cmds=[
            [find("bcftools"), "isec", "-n+2", "-w1", "-Oz", "-o", cons, *produced],
            [find("bcftools"), "index", "-t", cons]]))
        add_annotation(r, cons, cfg, ref, out)
        primary = cons
    if primary is None or not cfg.get("annotation", {}).get("enabled", True):
        return None
    # MAF from the primary call set (consensus when two or more callers ran)
    from .. import maf as mafmod
    ann = primary.with_name(primary.name.replace(".vcf.gz", ".annotated.vcf.gz"))
    tsv = primary.with_name(primary.name.replace(".vcf.gz", ".annotated.tsv"))
    out_maf = d / f"{pid}.maf"
    caller = "consensus" if primary.name.endswith(".consensus.vcf.gz") else primary.name[len(pid) + 1:].split(".")[0]
    r.add(Task(f"maf_{pid}", [out_maf], inputs=[tsv], cmds=[
        lambda: mafmod.vcf_to_maf(ann, out_maf, t.sample, n.sample if n else None, caller)]))
    return out_maf



def add_annotation(r: Runner, vcf: Path, cfg: dict, ref: Reference, out: Path) -> None:
    """Annotated VCF + flat TSV next to the input VCF."""
    if not cfg.get("annotation", {}).get("enabled", True):
        return
    stem = vcf.name.replace(".vcf.gz", "")
    ann = vcf.with_name(stem + ".annotated.vcf.gz")
    tsv = vcf.with_name(stem + ".annotated.tsv")
    a = cfg.get("annotation", {})
    cache = out / "annotation_cache.json"
    r.add(Task(f"annotate_{stem}", [tsv], inputs=[vcf], cmds=[
        lambda: annotate.annotate_vcf(vcf, ann, ref, cfg),
        lambda: annotate.report(ann, tsv, a.get("online", False), cache, a.get("max_online", 5000))]))


def _call_regions(r: Runner, cfg: dict, d: Path) -> list:
    """Strelka / DeepVariant want a bgzipped + indexed BED of target regions."""
    bed = cfg.get("targets_bed")
    if not bed:
        return []
    gz = d / "call_regions.bed.gz"
    return [gz, lambda: _bgzip_bed(bed, gz)]


def _bgzip_bed(bed, gz: Path) -> None:
    import gzip as _g
    import subprocess
    gz.parent.mkdir(parents=True, exist_ok=True)
    op = _g.open if str(bed).endswith(".gz") else open
    rows = []
    with op(bed, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and f[1].isdigit():
                rows.append((f[0], int(f[1]), int(f[2])))
    rows.sort()
    plain = gz.with_suffix("")
    plain.write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b in rows))
    subprocess.run([find("bgzip"), "-f", str(plain)], check=True)
    subprocess.run([find("tabix"), "-f", "-p", "bed", str(gz)], check=True)


def _plain_bed(bed, out: Path) -> None:
    import gzip as _g
    out.parent.mkdir(parents=True, exist_ok=True)
    op = _g.open if str(bed).endswith(".gz") else open
    rows = []
    with op(bed, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and f[1].isdigit():
                rows.append((f[0], int(f[1]), int(f[2])))
    out.write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b in sorted(rows)))


def strelka_somatic(r: Runner, pid: str, tbam: Path, nbam: Path, cfg: dict, ref: Reference, d: Path) -> Path:
    from .. import extras
    run = d / "strelka2"
    final = d / f"{pid}.strelka2.vcf.gz"
    regions = _call_regions(r, cfg, d)
    bcf = find("bcftools")
    snv, ind = run / "results" / "variants" / "somatic.snvs.vcf.gz", run / "results" / "variants" / "somatic.indels.vcf.gz"
    conf = extras.cmd("configureStrelkaSomaticWorkflow.py", "--normalBam", nbam, "--tumorBam", tbam,
                      "--referenceFasta", ref.fasta, "--runDir", run,
                      *(["--exome"] if cfg.get("targets_bed") else []),
                      *(["--callRegions", regions[0]] if regions else []))
    r.add(Task(f"strelka2_{pid}", [final], inputs=[tbam, nbam], cmds=[
        *( [regions[1]] if regions else []),
        lambda: __import__("shutil").rmtree(run, ignore_errors=True),
        conf,
        extras.cmd_python("strelka") + [extras.path(run / "runWorkflow.py"), "-m", "local", "-j", cfg["threads"]],
        [bcf, "concat", "-a", "-Oz", "-o", d / "strelka2.concat.vcf.gz", snv, ind],
        [bcf, "sort", "-T", sort_tmp(), "-Oz", "-o", final, d / "strelka2.concat.vcf.gz"],
        [bcf, "index", "-t", "-f", final],
        lambda: (d / "strelka2.concat.vcf.gz").unlink(missing_ok=True),
        *([] if cfg.get("keep_intermediates") else [lambda: __import__("shutil").rmtree(run, ignore_errors=True)])]))
    return final


def strelka_germline(r: Runner, s, bam: Path, cfg: dict, ref: Reference, out: Path) -> None:
    from .. import extras
    d = out / "variants" / "germline" / s.sample
    run = d / "strelka2"
    final = d / f"{s.sample}.strelka2.germline.vcf.gz"
    regions = _call_regions(r, cfg, d)
    bcf = find("bcftools")
    r.add(Task(f"strelka2_germline_{s.sample}", [final], inputs=[bam], cmds=[
        *([regions[1]] if regions else []),
        lambda: __import__("shutil").rmtree(run, ignore_errors=True),
        extras.cmd("configureStrelkaGermlineWorkflow.py", "--bam", bam, "--referenceFasta", ref.fasta,
                   "--runDir", run, *(["--exome"] if cfg.get("targets_bed") else []),
                   *(["--callRegions", regions[0]] if regions else [])),
        extras.cmd_python("strelka") + [extras.path(run / "runWorkflow.py"), "-m", "local", "-j", cfg["threads"]],
        [bcf, "view", "-f", "PASS", "-Oz", "-o", final, run / "results" / "variants" / "variants.vcf.gz"],
        [bcf, "index", "-t", "-f", final],
        *([] if cfg.get("keep_intermediates") else [lambda: __import__("shutil").rmtree(run, ignore_errors=True)])]))
    add_annotation(r, final, cfg, ref, out)


def deepvariant(r: Runner, s, bam: Path, cfg: dict, ref: Reference, out: Path) -> None:
    """DeepVariant 1.6.1 with the same three steps and flags as Google's run_deepvariant,
    from the portable pack (no container)."""
    from .. import extras
    from ..resources import OS_RESERVE_GB
    d = out / "variants" / "germline" / s.sample
    final = d / f"{s.sample}.deepvariant.vcf.gz"
    tmp = d / "dv_tmp"
    model = "WGS" if s.assay == "WGS" else "WES"
    bed = cfg.get("targets_bed")
    plain = d / "dv_regions.bed"            # DeepVariant reads a plain .bed (not .bed.gz) for --regions
    regions = [plain, lambda: _plain_bed(bed, plain)] if bed else []
    # one make_examples shard per thread, about 1 GB RAM each
    shards = max(1, min(int(cfg["threads"]), int(float(cfg["max_memory_gb"]) - OS_RESERVE_GB)))
    P = extras.path
    examples = f"{P(tmp)}/make_examples.tfrecord@{shards}.gz"
    calls = f"{P(tmp)}/call_variants_output.tfrecord.gz"
    r.add(Task(f"deepvariant_{s.sample}", [final], inputs=[bam], cmds=[
        *([regions[1]] if regions else []),
        lambda: (__import__("shutil").rmtree(tmp, ignore_errors=True), tmp.mkdir(parents=True, exist_ok=True)),
        lambda: extras.dv_make_examples(shards, tmp / "make_examples.log", "--mode", "calling",
                                        "--ref", P(ref.fasta), "--reads", P(bam), "--examples", examples,
                                        "--channels", "insert_size",
                                        *(["--regions", P(regions[0])] if regions else [])),
        extras.dv_cmd("call_variants", "--outfile", calls, "--examples", examples,
                      "--checkpoint", extras.dv_model(model)),
        extras.dv_cmd("postprocess_variants", "--ref", P(ref.fasta), "--infile", calls, "--outfile", P(final),
                      "--cpus", shards),
        [find("bcftools"), "index", "-t", "-f", final],
        lambda: __import__("shutil").rmtree(tmp, ignore_errors=True)]))
    add_annotation(r, final, cfg, ref, out)
