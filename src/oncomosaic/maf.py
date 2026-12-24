"""Annotated somatic VCF -> MAF (GDC/TCGA column layout) and cohort MAF merging.

Works with bcftools csq (INFO/BCSQ, built in on every system) and with VEP (INFO/CSQ). Output is
deterministic: one row per PASS variant, most severe transcript consequence (already sorted)."""
from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

MAF_COLS = ["Hugo_Symbol", "Entrez_Gene_Id", "Center", "NCBI_Build", "Chromosome", "Start_Position",
            "End_Position", "Strand", "Variant_Classification", "Variant_Type", "Reference_Allele",
            "Tumor_Seq_Allele1", "Tumor_Seq_Allele2", "dbSNP_RS", "Tumor_Sample_Barcode",
            "Matched_Norm_Sample_Barcode", "HGVSc", "HGVSp", "HGVSp_Short", "Transcript_ID", "Consequence",
            "BIOTYPE", "t_depth", "t_ref_count", "t_alt_count", "n_depth", "n_ref_count", "n_alt_count",
            "t_vaf", "gnomAD_AF", "CLIN_SIG", "Caller"]

# consequence term (bcftools csq or VEP/SO) -> MAF Variant_Classification, in severity order
_CLASS = [
    ("frameshift", None), ("stop_gained", "Nonsense_Mutation"), ("stop_lost", "Nonstop_Mutation"),
    ("start_lost", "Translation_Start_Site"), ("splice_acceptor", "Splice_Site"), ("splice_donor", "Splice_Site"),
    ("inframe_deletion", "In_Frame_Del"), ("inframe_insertion", "In_Frame_Ins"),
    ("inframe_altering", None), ("missense", "Missense_Mutation"), ("protein_altering", "Missense_Mutation"),
    ("splice_region", "Splice_Region"), ("synonymous", "Silent"), ("stop_retained", "Silent"),
    ("5_prime_utr", "5'UTR"), ("3_prime_utr", "3'UTR"), ("non_coding", "RNA"), ("intron", "Intron"),
    ("upstream", "5'Flank"), ("downstream", "3'Flank"),
]
_AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
        "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
        "Y": "Tyr", "V": "Val", "*": "Ter"}


def classify(consequence: str, ref: str, alt: str) -> str:
    c = consequence.lower().lstrip("*")
    vtype = variant_type(ref, alt)
    for term, cls in _CLASS:
        if term in c:
            if term == "frameshift":
                return "Frame_Shift_Del" if vtype == "DEL" else "Frame_Shift_Ins"
            if term == "inframe_altering":
                return "In_Frame_Del" if vtype == "DEL" else "In_Frame_Ins"
            return cls
    return "IGR"


def variant_type(ref: str, alt: str) -> str:
    if len(ref) == len(alt):
        return {1: "SNP", 2: "DNP", 3: "TNP"}.get(len(ref), "ONP")
    return "DEL" if len(ref) > len(alt) else "INS"


def maf_alleles(pos: int, ref: str, alt: str):
    """VCF (anchored indels) -> MAF coordinates/alleles ('-' for empty)."""
    if len(ref) == len(alt):
        return pos, pos + len(ref) - 1, ref, alt
    k = 0
    while k < min(len(ref), len(alt)) and ref[k] == alt[k]:
        k += 1
    r, a = ref[k:] or "-", alt[k:] or "-"
    start = pos + k
    if r == "-":                       # insertion: between start-1 and start
        return start - 1, start, r, a
    return start, start + len(r) - 1, r, a


def hgvsp_short(aa: str) -> str:
    """bcftools csq '600V>600E' -> 'p.V600E'; '12G>12*' -> 'p.G12*'."""
    m = re.match(r"^(\d+)([A-Z*]+)>(\d+)([A-Z*]*)$", aa or "")
    if not m:
        return ""
    return f"p.{m.group(2)}{m.group(1)}{m.group(4) or 'del'}"


def hgvsp_long(short: str) -> str:
    m = re.match(r"^p\.([A-Z*])(\d+)([A-Z*])$", short)
    return f"p.{_AA3[m.group(1)]}{m.group(2)}{_AA3[m.group(3)]}" if m else short


def _open(p: Path):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def _ad(fmt: dict, ref: str = "", alt: str = "") -> tuple[int, int, int]:
    """(depth, ref, alt) from AD/DP (GATK, DeepVariant), RD/AD (VarScan) or tier-1 counts (Strelka2)."""
    try:
        if f"{ref}U" in fmt and f"{alt}U" in fmt and len(ref) == len(alt) == 1:      # Strelka2 SNV
            r, a = int(fmt[f"{ref}U"].split(",")[0]), int(fmt[f"{alt}U"].split(",")[0])
            return int(fmt.get("DP", r + a)), r, a
        if "TAR" in fmt and "TIR" in fmt:                                            # Strelka2 indel
            r, a = int(fmt["TAR"].split(",")[0]), int(fmt["TIR"].split(",")[0])
            return int(fmt.get("DP", r + a)), r, a
        if "AD" in fmt and "," in fmt["AD"]:
            ad = [int(x) for x in fmt["AD"].split(",") if x != "."]
            r, a = ad[0], sum(ad[1:])
        elif "RD" in fmt and "AD" in fmt:
            r, a = int(fmt["RD"]), int(fmt["AD"])
        else:
            return 0, 0, 0
        dp = int(fmt["DP"]) if fmt.get("DP", ".").isdigit() else r + a
        return max(dp, r + a), r, a
    except ValueError:
        return 0, 0, 0


def vcf_to_maf(vcf: Path, maf: Path, tumor: str, normal: str | None, caller: str = "") -> int:
    csq_fields = None
    rows = []
    with _open(vcf) as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ"):
                csq_fields = line.split("Format: ")[1].rstrip('">\n').split("|")
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                ti = next((i for i, s in enumerate(samples) if s in (tumor, "TUMOR")), len(samples) - 1)
                ni = next((i for i, s in enumerate(samples) if s in ((normal or "\0"), "NORMAL")), None)
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[6] not in ("PASS", "."):
                continue
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in f[7].split(";"))
            keys = f[8].split(":") if len(f) > 8 else []
            def sample(i):
                return dict(zip(keys, f[9 + i].split(":"))) if i is not None and len(f) > 9 + i else {}
            for alt in f[4].split(","):
                gene = tx = bio = cons = aa = hgvsc = ""
                if "BCSQ" in info:
                    b = info["BCSQ"].split(",")[0].split("|")
                    cons, gene, tx, bio = (b + ["", "", "", ""])[:4]
                    aa = b[5] if len(b) > 5 else ""
                    hgvsc = b[6] if len(b) > 6 else ""
                elif "CSQ" in info and csq_fields:
                    v = dict(zip(csq_fields, info["CSQ"].split(",")[0].split("|")))
                    cons, gene, tx, bio = v.get("Consequence", ""), v.get("SYMBOL", ""), v.get("Feature", ""), v.get("BIOTYPE", "")
                    hgvsc = v.get("HGVSc", "").split(":")[-1]
                    hp = v.get("HGVSp", "").split(":")[-1].replace("%3D", "=")
                    aa = ""
                    short = re.sub(r"([A-Z][a-z]{2})", lambda m: {y: x for x, y in _AA3.items()}.get(m.group(1), m.group(1)), hp)
                else:
                    short = ""
                s, e, r, a = maf_alleles(int(f[1]), f[3], alt)
                if "BCSQ" in info:
                    short = hgvsp_short(aa)
                    if "frameshift" in cons and short:
                        short = re.sub(r"(\d+).*$", r"\1fs", short)
                td, tr, ta = _ad(sample(ti), f[3], alt)
                nd, nr, na = _ad(sample(ni), f[3], alt) if ni is not None else (0, 0, 0)
                rows.append({
                    "Hugo_Symbol": gene or "Unknown", "Entrez_Gene_Id": "0", "Center": "OncoMOSAIC",
                    "NCBI_Build": "GRCh38", "Chromosome": f[0], "Start_Position": s, "End_Position": e,
                    "Strand": "+", "Variant_Classification": classify(cons, f[3], alt),
                    "Variant_Type": variant_type(f[3], alt),
                    "Reference_Allele": r, "Tumor_Seq_Allele1": r, "Tumor_Seq_Allele2": a,
                    "dbSNP_RS": f[2] if f[2].startswith("rs") else "", "Tumor_Sample_Barcode": tumor,
                    "Matched_Norm_Sample_Barcode": normal or "", "HGVSc": hgvsc, "HGVSp": hgvsp_long(short),
                    "HGVSp_Short": short, "Transcript_ID": tx, "Consequence": cons.lstrip("*"), "BIOTYPE": bio,
                    "t_depth": td, "t_ref_count": tr, "t_alt_count": ta, "n_depth": nd, "n_ref_count": nr,
                    "n_alt_count": na, "t_vaf": round(ta / td, 4) if td else "",
                    "gnomAD_AF": info.get("gnomAD_AF", ""), "CLIN_SIG": info.get("CLNSIG", ""), "Caller": caller})
    write(rows, maf)
    return len(rows)


def write(rows: list[dict], maf: Path) -> None:
    maf.parent.mkdir(parents=True, exist_ok=True)
    with maf.open("w", newline="") as fh:
        fh.write("#version 2.4\n")
        w = csv.DictWriter(fh, MAF_COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def merge(mafs: list[Path], out: Path) -> int:
    rows = []
    for m in mafs:
        with m.open() as fh:
            rows += list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))
    rows.sort(key=lambda r: (r["Tumor_Sample_Barcode"], r["Chromosome"], int(r["Start_Position"])))
    write(rows, out)
    return len(rows)
