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
for name, pat in (("mutect2", "*.mutect2.filtered.vcf.gz"), ("varscan2", "*.varscan2.vcf.gz"),
                  ("strelka2", "*.strelka2.vcf.gz"), ("consensus", "*.consensus.vcf.gz")):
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

# downstream outputs that must exist
expect = {"maf": list(res.rglob("*.maf")), "oncoplot": list((res / "mutations").glob("oncoplot.png")),
          "mutation_summary": list((res / "mutations").glob("SUMMARY.txt")),
          "deg_summary": list((res / "rna" / "deg").glob("SUMMARY.txt")),
          "deg_volcano": list((res / "rna" / "deg").glob("*_volcano.png"))}
report["outputs"] = {k: len(v) for k, v in expect.items()}
for f in expect["deg_summary"] + expect["mutation_summary"]:
    report[str(f.relative_to(res)).replace("\\", "/")] = f.read_text().splitlines()[:8]

checks = {}
for p in sorted(list(res.rglob("*.vcf.gz")) + list((res / "rna").rglob("*.tsv")) + list(res.rglob("*.maf"))):
    if "tmp" in p.parts or "work" in p.parts: continue
    checks[str(p.relative_to(res)).replace("\\", "/")] = records_md5(p)
report["checksums"] = checks
json.dump(report, sys.stdout, indent=1)
missing = [k for k, v in report["outputs"].items() if not v and k not in (sys.argv[3:] or [])]
if missing:
    print("\nMISSING OUTPUTS:", missing, file=sys.stderr); sys.exit(1)
