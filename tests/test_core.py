from pathlib import Path

import os
import pytest

from oncomosaic import pipeline, samplesheet
from oncomosaic.config import load_config
from oncomosaic.reference import Reference
from oncomosaic.workflows import rna

SHEET = """sample,patient,type,assay,fastq_1,fastq_2,idat_prefix
T1,P1,tumor,WES,t1.fq.gz,t2.fq.gz,
N1,P1,normal,WES,n1.fq.gz,n2.fq.gz,
T2,P2,tumor,WGS,x1.fq.gz,,
R1,P1,tumor,RNA,r1.fq.gz,r2.fq.gz,
M1,P1,tumor,METHEPIC,,,idat/S_R01C01
"""


def write(tmp_path, text=SHEET):
    p = tmp_path / "s.csv"
    p.write_text(text)
    return p


def test_load_and_pairs(tmp_path):
    sh = samplesheet.load(write(tmp_path), check_files=False)
    assert len(sh.samples) == 5
    pairs = {t.sample: (n.sample if n else None) for t, n in sh.tumor_normal_pairs()}
    assert pairs == {"T1": "N1", "T2": None}


@pytest.mark.parametrize("bad,msg", [
    ("T1,P1,tumour,WES,a,,", "type must be"),
    ("T1,P1,tumor,XYZ,a,,", "unknown assay"),
    ("T1,P1,tumor,WES,,,", "fastq_1 required"),
    ("T1,P1,tumor,METH450K,,,", "idat_prefix"),
])
def test_validation_errors(tmp_path, bad, msg):
    p = write(tmp_path, "sample,patient,type,assay,fastq_1,fastq_2,idat_prefix\n" + bad + "\n")
    with pytest.raises(samplesheet.SamplesheetError, match=msg):
        samplesheet.load(p, check_files=False)


def test_missing_files_detected(tmp_path):
    with pytest.raises(samplesheet.SamplesheetError, match="file not found"):
        samplesheet.load(write(tmp_path))


def test_dry_run_graph(tmp_path, monkeypatch):
    monkeypatch.setattr("oncomosaic.tools.find", lambda n: n)
    for mod in ("dna", "rna", "preprocess"):
        monkeypatch.setattr(f"oncomosaic.workflows.{mod}.find", lambda n: n)
    monkeypatch.setattr("oncomosaic.workflows.dna.java_jar", lambda j: ["java", "-jar", j])
    monkeypatch.setattr("oncomosaic.workflows.methylation.rscript", lambda s: ["R"])
    monkeypatch.setattr("oncomosaic.workflows.preprocess.fastqc", lambda *a: ["fastqc"])
    cfg = load_config(overrides={"threads": 2, "max_memory_gb": 8})
    sh = samplesheet.load(write(tmp_path), check_files=False)
    r = pipeline.build(sh, cfg, Reference(cfg, tmp_path / "ref"), tmp_path / "out", dry_run=True)
    names = {t.name for t in r.tasks}
    assert {"bwa_T1", "mutect2_T1_vs_N1", "varscan2_T1_vs_N1", "consensus_T1_vs_N1",
            "haplotypecaller_N1", "haplotypecaller_T2", "mutect2_T2_tumor_only",
            "hisat2_R1", "rna_matrices", "methylation_METHEPIC"} <= names
    assert "haplotypecaller_T1" not in names      # germline only from the matched normal


def test_dry_run_writes_nothing(tmp_path, monkeypatch, caplog):
    """A preview prints every command but never overwrites the logs of a real run."""
    import logging
    monkeypatch.setattr("oncomosaic.tools.find", lambda n: n)
    for mod in ("dna", "rna", "preprocess"):
        monkeypatch.setattr(f"oncomosaic.workflows.{mod}.find", lambda n: n)
    monkeypatch.setattr("oncomosaic.workflows.dna.java_jar", lambda j: ["java", "-jar", j])
    monkeypatch.setattr("oncomosaic.workflows.methylation.rscript", lambda s: ["R"])
    monkeypatch.setattr("oncomosaic.workflows.preprocess.fastqc", lambda *a: ["fastqc"])
    cfg = load_config(overrides={"threads": 2, "max_memory_gb": 8})
    sh = samplesheet.load(write(tmp_path), check_files=False)
    out = tmp_path / "out"
    (out / "logs").mkdir(parents=True)
    real = out / "logs" / "bwa_T1.log"
    real.write_text("real output of the last run\n")
    r = pipeline.build(sh, cfg, Reference(cfg, tmp_path / "ref"), out, dry_run=True)
    with caplog.at_level(logging.INFO):
        r.run()
    assert real.read_text() == "real output of the last run\n"
    assert sorted(p.name for p in (out / "logs").iterdir()) == ["bwa_T1.log"]
    assert "would run bwa_T1" in caplog.text and "    $ " in caplog.text
    assert not any(m.startswith("run ") for m in caplog.messages)


def test_mode_germline_only(tmp_path, monkeypatch):
    monkeypatch.setattr("oncomosaic.workflows.dna.java_jar", lambda j: ["java", "-jar", j])
    for mod in ("dna", "rna", "preprocess"):
        monkeypatch.setattr(f"oncomosaic.workflows.{mod}.find", lambda n: n)
    monkeypatch.setattr("oncomosaic.workflows.methylation.rscript", lambda s: ["R"])
    monkeypatch.setattr("oncomosaic.workflows.preprocess.fastqc", lambda *a: ["fastqc"])
    cfg = load_config(overrides={"mode": "germline", "threads": 1, "max_memory_gb": 4})
    sh = samplesheet.load(write(tmp_path), check_files=False)
    r = pipeline.build(sh, cfg, Reference(cfg, tmp_path), tmp_path / "o", dry_run=True)
    assert not any(t.name.startswith(("mutect2", "varscan2")) for t in r.tasks)


def test_tpm_math(tmp_path):
    gtf = tmp_path / "g.gtf"
    gtf.write_text(
        'chr1\tX\texon\t1\t1000\t.\t+\t.\tgene_id "A"; gene_name "GA"; gene_type "protein_coding";\n'
        'chr1\tX\texon\t500\t1500\t.\t+\t.\tgene_id "A"; gene_name "GA"; gene_type "protein_coding";\n'
        'chr1\tX\texon\t5001\t7000\t.\t-\t.\tgene_id "B"; gene_name "GB"; gene_type "lncRNA";\n')
    lengths, names, types = rna.gene_info(gtf)
    assert lengths == {"A": 1500, "B": 2000}
    raw = tmp_path / "c.txt"
    raw.write_text("A\t150\nB\t400\n__no_feature\t9\n")
    out = tmp_path / "s.counts.tsv"
    rna.write_expression(raw, out, lengths, names, types, "reverse")
    rows = [l.split("\t") for l in out.read_text().splitlines()[1:]]
    tpm = {r[0]: float(r[5]) for r in rows}
    assert abs(sum(tpm.values()) - 1e6) < 1
    assert abs(tpm["A"] / tpm["B"] - (150 / 1.5) / (400 / 2.0)) < 1e-3


def test_low_memory_budget():
    from oncomosaic.resources import plan
    b = plan({"max_memory_gb": 8, "threads": 8})
    assert b.low_memory and b.sort_mem_mb >= 128 and b.java_heap_gb <= 6 and b.hisat2_mmap is False
    b4 = plan({"max_memory_gb": 4, "threads": 4})
    assert b4.hisat2_mmap == (os.name != "nt") and b4.java_heap_gb >= 1 and b4.align_threads >= 1   # Windows HISAT2 has no --mm
    big = plan({"max_memory_gb": 64, "threads": 32})
    assert not big.low_memory and big.java_heap_gb == 16


def test_pipe_runner(tmp_path):
    import sys
    from oncomosaic.runner import Pipe, Runner, Task
    out = tmp_path / "o.txt"
    r = Runner(tmp_path)
    r.add(Task("p", [out], cmds=[Pipe([[sys.executable, "-c", "print('a\\nb\\nc')"],
                                        [sys.executable, "-c", "import sys; print(len(sys.stdin.read().split()))"]])],
               stdout=out))
    r.run()
    assert out.read_text().strip() == "3"


def test_index_paths_match_pack_layout(tmp_path):
    # packs are tarred from inside the pack dir: bwa pack holds bwa/GRCh38.*, extracted under root/bwa/
    from oncomosaic.config import load_config
    from oncomosaic.reference import Reference
    r = Reference(load_config(), tmp_path)
    assert r.bwa_index == tmp_path / "bwa" / "bwa" / "GRCh38"
    assert r.hisat2_index == tmp_path / "hisat2" / "hisat2" / "GRCh38"


def test_varscan_ss_expr(tmp_path):
    from oncomosaic.vcfutil import _ss_expr
    a = tmp_path / "a.vcf"; a.write_text('##INFO=<ID=SS,Number=1,Type=Integer,Description="x">\n#CHROM\n')
    b = tmp_path / "b.vcf"; b.write_text('##INFO=<ID=SS,Number=1,Type=String,Description="x">\n#CHROM\n')
    assert _ss_expr(a) == "INFO/SS==2" and _ss_expr(b) == 'INFO/SS="2"'


def test_bcsq_order_is_deterministic():
    from oncomosaic.annotate import _csq_key
    a = ["synonymous|KREMEN1|ENST00000943422.2|protein_coding|+|489R|x",
         "missense|KREMEN1|ENST00000863397.2|protein_coding|+|455R>455C|y",
         "synonymous|KREMEN1|ENST00000863397.2|protein_coding|+|455R|z"]
    s1 = sorted(a, key=_csq_key); s2 = sorted(reversed(a), key=_csq_key)
    assert s1 == s2 and s1[0].startswith("missense") and "863397" in s1[1]


def test_wsl_path_mapping():
    from oncomosaic import wsl
    assert wsl.to_linux("C:\\Users\\a\\x.bam") == "/mnt/c/Users/a/x.bam"
    assert wsl.wrap(["STAR", "E:\\d\\r1.fq"])[-1] == "/mnt/e/d/r1.fq"


def test_deg_groups_from_condition_or_type():
    from oncomosaic.samplesheet import Sample
    assert Sample("T", "P", "tumor", "RNA").group == "tumor"
    assert Sample("T", "P", "tumor", "RNA", condition="treated").group == "treated"


def test_cli_flags_and_set():
    import argparse
    from oncomosaic import cli
    from oncomosaic.config import load_config
    p = argparse.ArgumentParser(); cli._run_args(p)
    a = p.parse_args(["s.csv", "--min-vaf", "0.02", "--somatic-callers", "mutect2", "--no-bqsr",
                      "--deg-methods", "deseq2", "--set", "rna.deg.top_heatmap=100"])
    cfg = load_config(); cli.apply_flags(cfg, a)
    assert cfg["dna"]["somatic"]["min_vaf"] == 0.02 and cfg["dna"]["somatic"]["callers"] == ["mutect2"]
    assert cfg["dna"]["bqsr"] is False and cfg["rna"]["deg"]["methods"] == ["deseq2"]
    assert cfg["rna"]["deg"]["top_heatmap"] == 100


def test_submit_forwards_run_args():
    from oncomosaic import cli
    f = cli._forward(["submit", "x.csv", "--scheduler", "slurm", "--partition", "p", "--threads", "8",
                      "--min-vaf", "0.02", "--print"])
    assert f == ["x.csv", "--min-vaf", "0.02"]


def test_maf_conversion(tmp_path):
    import gzip
    from oncomosaic import maf
    v = tmp_path / "t.vcf.gz"
    with gzip.open(v, "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN\tT\n")
        f.write("chr7\t140753336\t.\tA\tT\t.\tPASS\tBCSQ=missense|BRAF|ENST1|protein_coding|-|600V>600E|x\tGT:AD:DP\t0/0:30,0:30\t0/1:20,18:38\n")
        f.write("chr17\t7675088\t.\tCT\tC\t.\tPASS\tBCSQ=frameshift|TP53|ENST2|protein_coding|-|175R>175|x\tGT:AD:DP\t0/0:25,0:25\t0/1:10,12:22\n")
        f.write("chr1\t100\t.\tG\tA\t.\tweak\t.\tGT:AD\t0/0:1,0\t0/1:1,1\n")
    assert maf.vcf_to_maf(v, tmp_path / "t.maf", "T", "N") == 2
    rows = [l.split("\t") for l in open(tmp_path / "t.maf") if not l.startswith(("#", "Hugo"))]
    assert rows[0][8] == "Missense_Mutation" and rows[0][18] == "p.V600E" and rows[0][24] == "18"
    assert rows[1][8] == "Frame_Shift_Del" and rows[1][5] == "7675089" and rows[1][12] == "-" and rows[1][18] == "p.R175fs"
