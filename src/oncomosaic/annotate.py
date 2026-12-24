"""Variant annotation: offline consequences (bcftools csq + GENCODE), ClinVar, gnomAD AF,
optional online enrichment (MyVariant.info batch API, cached, retried), flat TSV report."""
from __future__ import annotations

import csv
import gzip
import json
import logging
import subprocess
from collections import defaultdict
from pathlib import Path

from .download import get_json
from .tools import find

log = logging.getLogger("oncomosaic")


def gencode_to_csq_gff(src: Path, dest: Path) -> Path:
    """Convert GENCODE GFF3 to the Ensembl-style GFF3 layout bcftools csq expects."""
    if dest.exists():
        return dest
    attrs = lambda col: dict(kv.split("=", 1) for kv in col.strip().split(";") if "=" in kv)
    tx_cds: dict[str, list[int]] = defaultdict(list)
    lines = []
    with gzip.open(src, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            lines.append(f)
            if f[2] == "CDS":
                tx_cds[attrs(f[8])["Parent"]] += [int(f[3]), int(f[4])]
    tmp = dest.with_suffix(".tmp")
    with gzip.open(tmp, "wt") as out:
        out.write("##gff-version 3\n")
        for f in lines:
            a, t = attrs(f[8]), f[2]
            if t == "gene":
                col = f"ID=gene:{a['gene_id']};Name={a.get('gene_name', a['gene_id'])};biotype={a.get('gene_type', '')}"
            elif t == "transcript":
                col = f"ID=transcript:{a['transcript_id']};Parent=gene:{a['gene_id']};Name={a.get('transcript_name', '')};biotype={a.get('transcript_type', '')}"
                if "Ensembl_canonical" in a.get("tag", ""):
                    col += ";tag=Ensembl_canonical"
            elif t in ("exon", "CDS", "UTR"):
                if t == "UTR":
                    cds = tx_cds.get(a["Parent"])
                    if not cds:
                        continue
                    upstream = int(f[4]) < min(cds) if f[6] == "+" else int(f[3]) > max(cds)
                    t = "five_prime_UTR" if upstream else "three_prime_UTR"
                col = f"Parent=transcript:{a['Parent']}"
            else:
                continue
            out.write("\t".join(f[:2] + [t] + f[3:8] + [col]) + "\n")
    tmp.replace(dest)
    return dest


_SEVERITY = ["stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost", "stop_lost",
             "inframe_deletion", "inframe_insertion", "inframe_altering", "missense", "splice_region",
             "start_retained", "stop_retained", "synonymous", "5_prime_utr", "3_prime_utr", "non_coding",
             "coding_sequence", "intron", "intergenic"]


def _csq_key(entry: str):
    f = entry.split("|")
    con = f[0].lstrip("*@")
    first = con.split("&")[0]
    rank = _SEVERITY.index(first) if first in _SEVERITY else len(_SEVERITY)
    return (rank, f[2] if len(f) > 2 else "", entry)


def sort_bcsq(src: Path, dest: Path) -> None:
    """bcftools csq lists transcripts in hash order, which differs between platforms. Rewrite
    INFO/BCSQ most-severe first, then by transcript ID, so output is identical everywhere."""
    bcf = find("bcftools")
    rd = subprocess.Popen([bcf, "view", str(src)], stdout=subprocess.PIPE)
    wr = subprocess.Popen([bcf, "view", "-Oz", "-o", str(dest), "-"], stdin=subprocess.PIPE)
    for raw in rd.stdout:
        if not raw.startswith(b"#") and b"BCSQ=" in raw:
            f = raw.rstrip(b"\r\n").split(b"\t")
            info = f[7].decode().split(";")
            for i, kv in enumerate(info):
                if kv.startswith("BCSQ="):
                    info[i] = "BCSQ=" + ",".join(sorted(kv[5:].split(","), key=_csq_key))
            f[7] = ";".join(info).encode()
            raw = b"\t".join(f) + b"\n"
        wr.stdin.write(raw)
    wr.stdin.close()
    if rd.wait() or wr.wait():
        raise subprocess.CalledProcessError(1, "sort_bcsq")


def _run(cmd):
    r = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{cmd[0]} {cmd[1]} failed:\n{r.stderr[-4000:]}")


def vep_gff(src: Path, dest: Path) -> Path:
    """GENCODE GFF3 sorted, bgzipped and tabix-indexed, as Ensembl VEP's --gff option requires."""
    if dest.exists() and Path(str(dest) + ".tbi").exists():
        return dest
    rows = []
    with gzip.open(src, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                f = line.split("\t", 4)
                rows.append((f[0], int(f[3]), line))
    rows.sort(key=lambda x: (x[0], x[1]))
    plain = dest.with_suffix("")
    with open(plain, "w") as o:
        o.writelines(r[2] for r in rows)
    _run([find("bgzip"), "-f", str(plain)])
    _run([find("tabix"), "-f", "-p", "gff", str(dest)])
    return dest


def run_vep(vcf: Path, out: Path, ref, cfg: dict) -> None:
    from . import extras
    gff = vep_gff(ref.gff3, ref.root / "core" / "gencode.vep.gff3.gz")
    _run(extras.cmd("vep", "--input_file", vcf, "--output_file", out, "--vcf", "--compress_output", "bgzip",
                    "--gff", gff, "--fasta", ref.fasta, "--symbol", "--hgvs", "--biotype", "--canonical",
                    "--numbers", "--pick", "--pick_order", "canonical,biotype,rank,length", "--allele_number",
                    "--fork", max(1, min(8, int(cfg.get("threads", 1)))), "--buffer_size", "2000",
                    "--no_stats", "--force_overwrite"))


def annotate_vcf(vcf: Path, out_vcf: Path, ref, cfg: dict) -> Path:
    bcf = find("bcftools")
    tmp1 = out_vcf.with_suffix(".csq.vcf.gz")
    if cfg.get("annotation", {}).get("engine") == "vep":
        run_vep(vcf, tmp1, ref, cfg)
    else:
        gff = gencode_to_csq_gff(ref.gff3, ref.root / "core" / "gencode.csq.gff3.gz")
        _run([bcf, "csq", "-f", str(ref.fasta), "-g", str(gff), "-l", "-s", "-", "--force",
              "-Oz", "-o", str(tmp0 := out_vcf.with_suffix(".csq0.vcf.gz")), str(vcf)])
        sort_bcsq(tmp0, tmp1)
        tmp0.unlink(missing_ok=True)
    _run([bcf, "index", "-t", "-f", str(tmp1)])
    cur = tmp1
    for key, cols in (("clinvar", "INFO/CLNSIG,INFO/CLNDN,INFO/CLNREVSTAT"),
                      ("gnomad", "INFO/gnomAD_AF:=INFO/AF")):
        src = ref.known(key)
        if not src.exists():
            continue
        nxt = out_vcf.with_suffix(f".{key}.vcf.gz")
        hdr = out_vcf.with_suffix(".hdr")
        hdr.write_text('##INFO=<ID=gnomAD_AF,Number=A,Type=Float,Description="gnomAD allele frequency">\n')
        cmd = [bcf, "annotate", "-a", str(src), "-c", cols, "-Oz", "-o", str(nxt), str(cur)]
        if key == "gnomad":
            cmd[2:2] = ["-h", str(hdr)]
        _run(cmd)
        _run([bcf, "index", "-t", "-f", str(nxt)])
        if cur != tmp1:
            cur.unlink(); Path(str(cur) + ".tbi").unlink(missing_ok=True)
        cur = nxt
        hdr.unlink(missing_ok=True)
    cur.replace(out_vcf)
    Path(str(cur) + ".tbi").replace(Path(str(out_vcf) + ".tbi"))
    if tmp1.exists() and tmp1 != cur:
        tmp1.unlink(); Path(str(tmp1) + ".tbi").unlink(missing_ok=True)
    return out_vcf


def report(vcf: Path, tsv: Path, online: bool = False, cache: Path | None = None, max_online: int = 5000) -> Path:
    """Flatten an annotated VCF into a per-variant table (PASS records)."""
    bcf = find("bcftools")
    hdr = subprocess.run([bcf, "view", "-h", str(vcf)], capture_output=True, text=True, check=True).stdout
    vep = "##INFO=<ID=CSQ" in hdr
    tag = "CSQ" if vep else "BCSQ"
    have = lambda t: f"##INFO=<ID={t}," in hdr
    fields = [f"%INFO/{t}" if have(t) else "." for t in (tag, "CLNSIG", "CLNDN", "gnomAD_AF")]
    fmt_keys = [k for k in ("GT", "AD", "DP") if f"##FORMAT=<ID={k}," in hdr] or ["GT"]
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t" + "\t".join(fields) + "[\t%SAMPLE=" + ":".join(f"%{k}" for k in fmt_keys) + "]\n"
    q = subprocess.run([bcf, "query", "-f", fmt, "-i", 'FILTER="PASS" || FILTER="."', str(vcf)],
                       capture_output=True, text=True, check=True).stdout.splitlines()
    vfields = hdr.split("##INFO=<ID=CSQ", 1)[1].split("Format: ", 1)[1].split('"', 1)[0].split("|") if vep else []
    rows = []
    for line in q:
        f = line.split("\t")
        csq = f[5].split(",")[0].split("|") if f[5] not in (".", "") else []
        if vep and csq:
            v = dict(zip(vfields, csq))
            csq = [v.get("Consequence", ""), v.get("SYMBOL", ""), v.get("Feature", ""), v.get("BIOTYPE", ""), "",
                   v.get("HGVSp", "").split(":")[-1], v.get("HGVSc", "").split(":")[-1]]
        rows.append({"chrom": f[0], "pos": f[1], "ref": f[2], "alt": f[3], "filter": f[4],
                     "consequence": csq[0] if csq else "", "gene": csq[1] if len(csq) > 1 else "",
                     "transcript": csq[2] if len(csq) > 2 else "", "aa_change": csq[5] if len(csq) > 5 else "",
                     "clinvar": f[6], "clinvar_disease": f[7], "gnomad_af": f[8], "samples": ";".join(f[9:])})
    if online and rows:
        enrich_online(rows[:max_online], cache)
    with tsv.open("w", newline="") as fh:
        keys = list(rows[0].keys()) if rows else ["chrom", "pos", "ref", "alt"]
        for r in rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        w = csv.DictWriter(fh, keys, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader(); w.writerows(rows)
    return tsv


def enrich_online(rows: list[dict], cache: Path | None) -> None:
    """MyVariant.info batch lookup (1000 ids/request) with on-disk cache; failures are non-fatal."""
    cache_data = json.loads(cache.read_text()) if cache and cache.exists() else {}
    hg = lambda r: f"{r['chrom']}:g.{r['pos']}{r['ref']}>{r['alt']}" if len(r["ref"]) == len(r["alt"]) == 1 else None
    todo = [i for i in {hg(r) for r in rows} if i and i not in cache_data]
    fields = "dbsnp.rsid,cadd.phred,cosmic.cosmic_id,gnomad_genome.af.af,clinvar.rcv.clinical_significance"
    try:
        for k in range(0, len(todo), 1000):
            batch = todo[k:k + 1000]
            res = get_json("https://myvariant.info/v1/variant?assembly=hg38",
                           data=f"ids={','.join(batch)}&fields={fields}".encode(),
                           headers={"Content-Type": "application/x-www-form-urlencoded"})
            for hit in res:
                d = {}
                if not hit.get("notfound"):
                    d["rsid"] = (hit.get("dbsnp") or {}).get("rsid", "")
                    d["cadd_phred"] = (hit.get("cadd") or {}).get("phred", "")
                    cos = hit.get("cosmic")
                    d["cosmic_id"] = (cos[0] if isinstance(cos, list) else cos or {}).get("cosmic_id", "")
                cache_data[hit["query"]] = d
    except Exception as e:  # offline or API down: keep offline annotation
        log.warning("online annotation skipped: %s", e)
    for r in rows:
        r.update(cache_data.get(hg(r) or "", {}))
    if cache:
        cache.write_text(json.dumps(cache_data))
