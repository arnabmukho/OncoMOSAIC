"""Samplesheet parsing and validation."""
from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

ASSAYS = {"WES", "WGS", "TARGETED", "RNA", "METH450K", "METHEPIC", "METHEPICV2"}
DNA_ASSAYS = {"WES", "WGS", "TARGETED"}
METH_ASSAYS = {"METH450K", "METHEPIC", "METHEPICV2"}
# Friendly spellings accepted in samplesheets and the GUI
ASSAY_ALIASES = {"450K": "METH450K", "HM450": "METH450K", "EPIC": "METHEPIC", "850K": "METHEPIC",
                 "EPICV2": "METHEPICV2", "EPIC2": "METHEPICV2", "RNASEQ": "RNA", "PANEL": "TARGETED"}


def normalise_assay(a: str) -> str:
    a = a.strip().upper().replace("-", "").replace("_", "")
    return ASSAY_ALIASES.get(a, a)
TYPES = {"tumor", "normal"}
REQUIRED = ("sample", "patient", "type", "assay")


class SamplesheetError(ValueError):
    pass


@dataclass
class Sample:
    sample: str
    patient: str
    type: str
    assay: str
    fastq_1: Path | None = None
    fastq_2: Path | None = None
    idat_prefix: Path | None = None
    condition: str = ""          # optional DEG group; defaults to type (tumor / normal)

    @property
    def group(self) -> str:
        return self.condition or self.type

    @property
    def paired_end(self) -> bool:
        return self.fastq_2 is not None


@dataclass
class Samplesheet:
    samples: list[Sample] = field(default_factory=list)

    def by_assay(self, *assays: str) -> list[Sample]:
        return [s for s in self.samples if s.assay in assays]

    def tumor_normal_pairs(self) -> list[tuple[Sample, Sample | None]]:
        """Pair each DNA tumor with the normal of the same patient and assay (None = tumor-only)."""
        pairs = []
        for t in self.samples:
            if t.assay in DNA_ASSAYS and t.type == "tumor":
                normals = [n for n in self.samples
                           if n.patient == t.patient and n.assay == t.assay and n.type == "normal"]
                pairs.append((t, normals[0] if normals else None))
        return pairs


def _path(value: str, base: Path) -> Path | None:
    value = (value or "").strip()
    if not value:
        return None
    p = Path(value)
    return p if p.is_absolute() else (base / p)


def load(path: str | Path, check_files: bool = True) -> Samplesheet:
    path = Path(path)
    base = path.resolve().parent
    delim = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    with path.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        cols = {c.strip().lower() for c in (reader.fieldnames or [])}
        missing = [c for c in REQUIRED if c not in cols]
        if missing:
            raise SamplesheetError(f"missing columns: {', '.join(missing)}")
        rows = [{k.strip().lower(): (v or "").strip() for k, v in r.items() if k} for r in reader]

    sheet, seen, errors = Samplesheet(), set(), []
    for i, r in enumerate(rows, start=2):
        if not any(r.values()):
            continue
        s = Sample(
            sample=r["sample"], patient=r["patient"],
            type=r["type"].lower(), assay=normalise_assay(r["assay"]),
            fastq_1=_path(r.get("fastq_1", ""), base),
            fastq_2=_path(r.get("fastq_2", ""), base),
            idat_prefix=_path(r.get("idat_prefix", ""), base),
            condition=r.get("condition", ""),
        )
        if not s.sample or any(c in s.sample for c in " /\\:"):
            errors.append(f"line {i}: invalid sample name '{s.sample}'")
        if s.sample in seen:
            errors.append(f"line {i}: duplicate sample '{s.sample}'")
        seen.add(s.sample)
        if s.type not in TYPES:
            errors.append(f"line {i}: type must be tumor or normal, got '{s.type}'")
        if s.assay not in ASSAYS:
            errors.append(f"line {i}: unknown assay '{s.assay}' (allowed: {', '.join(sorted(ASSAYS))})")
        if s.assay in METH_ASSAYS:
            if not s.idat_prefix:
                errors.append(f"line {i}: methylation sample needs idat_prefix")
            elif check_files:
                for ch in ("Grn", "Red"):
                    if not Path(f"{s.idat_prefix}_{ch}.idat").exists() and \
                       not Path(f"{s.idat_prefix}_{ch}.idat.gz").exists():
                        errors.append(f"line {i}: missing {s.idat_prefix}_{ch}.idat")
        elif s.assay in ASSAYS:
            if not s.fastq_1:
                errors.append(f"line {i}: fastq_1 required for {s.assay}")
            elif check_files:
                for fq in (s.fastq_1, s.fastq_2):
                    if fq and not fq.exists():
                        errors.append(f"line {i}: file not found {fq}")
        sheet.samples.append(s)
    if errors:
        raise SamplesheetError("\n".join(errors))
    if not sheet.samples:
        raise SamplesheetError("samplesheet contains no samples")
    return sheet
