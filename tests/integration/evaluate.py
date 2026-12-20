"""Evaluate an OncoMOSAIC run: somatic SNV precision/recall vs SEQC2 truth, and platform-neutral checksums."""
import gzip, hashlib, json, sys
from pathlib import Path

res, data = Path(sys.argv[1]), Path(sys.argv[2])
bed = [(l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(data / "targets_chr22.bed")]

def in_bed(c, p):
    return any(c == bc and s < p <= e for bc, s, e in bed)

def snvs(vcf, pass_only=True):
    out = set()
    with gzip.open(vcf, "rt") as fh:
        for l in fh:
            if l.startswith("#"): continue
            f = l.split("\t")
            if pass_only and f[6] not in ("PASS", "."): continue
            for alt in f[4].split(","):
                if len(f[3]) == 1 and len(alt) == 1 and in_bed(f[0], int(f[1])):
                    out.add((f[0], int(f[1]), f[3], alt))
    return out

truth = snvs(data / "truth_snv.vcf.gz", pass_only=False)
report = {"truth_snvs_in_targets": len(truth)}
for name, pat in (("mutect2", "*.mutect2.filtered.vcf.gz"), ("varscan2", "*.varscan2.vcf.gz"), ("consensus", "*.consensus.vcf.gz")):
    hits = list((res / "variants" / "somatic").rglob(pat))
    hits = [h for h in hits if "annotated" not in h.name]
    if not hits: continue
    calls = snvs(hits[0])
    tp = len(calls & truth)
    report[name] = {"calls": len(calls), "tp": tp,
                    "precision": round(tp / len(calls), 3) if calls else None,
                    "recall": round(tp / len(truth), 3) if truth else None}

def records_md5(path):
    h = hashlib.md5()
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for l in fh:
            if not l.startswith("#"): h.update(l.encode())
    return h.hexdigest()

checks = {}
for p in sorted(list(res.rglob("*.vcf.gz")) + list((res / "rna").rglob("*.tsv"))):
    if "tmp" in p.parts or "work" in p.parts: continue
    checks[str(p.relative_to(res)).replace("\\", "/")] = records_md5(p)
report["checksums"] = checks
json.dump(report, sys.stdout, indent=1)
