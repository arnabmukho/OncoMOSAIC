"""OncoMOSAIC desktop application (PySide6). Runs the CLI engine as a subprocess."""
from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

import yaml
from PySide6.QtCore import QProcess, Qt
from PySide6.QtGui import QFont, QTextCursor
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QFileDialog, QFormLayout, QGroupBox,
                               QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMainWindow, QMessageBox,
                               QPlainTextEdit, QPushButton, QSpinBox, QTableWidget, QTableWidgetItem,
                               QTabWidget, QVBoxLayout, QWidget)

from . import __version__, samplesheet
from .config import load_config
from .reference import Reference

COLS = ["sample", "patient", "type", "assay", "fastq_1", "fastq_2", "idat_prefix"]


def cli_command() -> list[str]:
    """How to invoke the engine: bundled CLI executable when frozen, else this Python."""
    if getattr(sys, "frozen", False):
        exe = Path(sys.executable).with_name("oncomosaic-cli" + (".exe" if os.name == "nt" else ""))
        return [str(exe)]
    return [sys.executable, "-m", "oncomosaic.cli"]


def browse(parent, edit: QLineEdit, mode="file", filt="All files (*)"):
    def go():
        if mode == "dir":
            p = QFileDialog.getExistingDirectory(parent, "Select folder")
        else:
            p, _ = QFileDialog.getOpenFileName(parent, "Select file", "", filt)
        if p:
            edit.setText(p)
    return go


def path_row(parent, edit, mode="file", filt="All files (*)"):
    w = QWidget(); h = QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 0)
    b = QPushButton("Browse…"); b.clicked.connect(browse(parent, edit, mode, filt))
    h.addWidget(edit); h.addWidget(b)
    return w


class Main(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"OncoMOSAIC {__version__} — multi-omics cancer analysis")
        self.resize(1150, 800)
        self.cfg = load_config()
        self.proc: QProcess | None = None
        tabs = QTabWidget(); self.setCentralWidget(tabs)
        tabs.addTab(self._samples_tab(), "1 · Samples")
        tabs.addTab(self._options_tab(), "2 · Options")
        tabs.addTab(self._run_tab(), "3 · Run")
        self.tabs = tabs

    # ---------------- samples ----------------
    def _samples_tab(self):
        w = QWidget(); v = QVBoxLayout(w)
        top = QHBoxLayout()
        self.sheet_path = QLineEdit(); self.sheet_path.setPlaceholderText("samplesheet .csv / .tsv")
        for text, fn in (("Open…", self.open_sheet), ("Save as…", self.save_sheet),
                         ("Add row", self.add_row), ("Remove row", self.remove_row),
                         ("Add FASTQ…", self.add_fastq), ("Validate", self.validate)):
            b = QPushButton(text); b.clicked.connect(fn); top.addWidget(b)
        v.addLayout(top)
        v.addWidget(self.sheet_path)
        self.table = QTableWidget(0, len(COLS)); self.table.setHorizontalHeaderLabels(COLS)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        v.addWidget(self.table)
        v.addWidget(QLabel("type: tumor / normal · assay: WES, WGS, TARGETED, RNA, METH450K, METHEPIC, METHEPICV2 · "
                           "tumors pair with the normal of the same patient; idat_prefix = path without _Grn.idat"))
        return w

    def add_row(self, values=None):
        r = self.table.rowCount(); self.table.insertRow(r)
        for c, val in enumerate(values or ["", "", "tumor", "WES", "", "", ""]):
            self.table.setItem(r, c, QTableWidgetItem(str(val)))

    def remove_row(self):
        for r in sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True):
            self.table.removeRow(r)

    def add_fastq(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Select FASTQ files", "", "FASTQ (*.fastq.gz *.fq.gz *.fastq *.fq)")
        groups: dict[str, list[str]] = {}
        for f in sorted(files):
            n = Path(f).name
            for tag in ("_R1", "_R2", "_1.", "_2."):
                if tag in n:
                    key = n.split(tag)[0]; break
            else:
                key = n.split(".")[0]
            groups.setdefault(key, []).append(f)
        for key, fs in groups.items():
            self.add_row([key, key.split("_")[0], "tumor", "WES", fs[0], fs[1] if len(fs) > 1 else "", ""])

    def open_sheet(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open samplesheet", "", "Samplesheet (*.csv *.tsv *.txt)")
        if not p:
            return
        import csv
        self.sheet_path.setText(p)
        self.table.setRowCount(0)
        delim = "\t" if p.lower().endswith((".tsv", ".txt")) else ","
        with open(p, newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh, delimiter=delim):
                row = {k.strip().lower(): (v or "").strip() for k, v in row.items() if k}
                self.add_row([row.get(c, "") for c in COLS])

    def write_sheet(self, path: str):
        import csv
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n"); w.writerow(COLS)
            for r in range(self.table.rowCount()):
                w.writerow([(self.table.item(r, c).text() if self.table.item(r, c) else "").strip()
                            for c in range(len(COLS))])

    def save_sheet(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save samplesheet", "samplesheet.csv", "CSV (*.csv)")
        if p:
            self.write_sheet(p); self.sheet_path.setText(p)

    def current_sheet(self) -> str:
        p = self.sheet_path.text().strip()
        if not p:
            p = str(Path(tempfile.gettempdir()) / "oncomosaic_samplesheet.csv")
            self.sheet_path.setText(p)
        self.write_sheet(p)
        return p

    def validate(self) -> bool:
        try:
            s = samplesheet.load(self.current_sheet())
        except Exception as e:
            QMessageBox.warning(self, "Samplesheet problems", str(e)); return False
        pairs = s.tumor_normal_pairs()
        QMessageBox.information(self, "Samplesheet OK",
            f"{len(s.samples)} samples\n{sum(1 for _, n in pairs if n)} tumor/normal pairs, "
            f"{sum(1 for _, n in pairs if not n)} tumor-only")
        return True

    # ---------------- options ----------------
    def _options_tab(self):
        c = self.cfg
        w = QWidget(); outer = QHBoxLayout(w)
        left, right = QVBoxLayout(), QVBoxLayout(); outer.addLayout(left); outer.addLayout(right)

        g = QGroupBox("General"); f = QFormLayout(g)
        self.outdir = QLineEdit(str(Path.home() / "OncoMOSAIC_results"))
        f.addRow("Output folder", path_row(self, self.outdir, "dir"))
        self.refdir = QLineEdit(str(Reference(c).root))
        f.addRow("Reference folder", path_row(self, self.refdir, "dir"))
        self.threads = QSpinBox(); self.threads.setRange(1, 256); self.threads.setValue(c["threads"])
        self.memory = QSpinBox(); self.memory.setRange(2, 2048); self.memory.setValue(c["max_memory_gb"]); self.memory.setSuffix(" GB")
        f.addRow("Threads", self.threads); f.addRow("Max memory", self.memory)
        self.keep = QCheckBox("Keep intermediate files (uses more disk)")
        f.addRow(self.keep)
        left.addWidget(g)

        g = QGroupBox("DNA: WES / WGS / targeted"); f = QFormLayout(g)
        self.germline = QCheckBox("Germline"); self.germline.setChecked(True)
        self.somatic = QCheckBox("Somatic"); self.somatic.setChecked(True)
        hb = QWidget(); hh = QHBoxLayout(hb); hh.setContentsMargins(0, 0, 0, 0); hh.addWidget(self.germline); hh.addWidget(self.somatic)
        f.addRow("Variant calling", hb)
        self.bed = QLineEdit(); self.bed.setPlaceholderText("optional: capture / panel BED")
        f.addRow("Target BED", path_row(self, self.bed, "file", "BED (*.bed *.bed.gz *.txt)"))
        self.padding = QSpinBox(); self.padding.setRange(0, 5000); self.padding.setValue(c["interval_padding"])
        f.addRow("Interval padding (bp)", self.padding)
        self.bqsr = QCheckBox("Base quality recalibration (BQSR)"); self.bqsr.setChecked(c["dna"]["bqsr"]); f.addRow(self.bqsr)
        self.m2 = QCheckBox("Mutect2"); self.m2.setChecked(True)
        self.vs = QCheckBox("VarScan2"); self.vs.setChecked(True)
        hb = QWidget(); hh = QHBoxLayout(hb); hh.setContentsMargins(0, 0, 0, 0); hh.addWidget(self.m2); hh.addWidget(self.vs)
        f.addRow("Somatic callers", hb)
        self.tonly = QCheckBox("Allow tumor-only somatic calling"); self.tonly.setChecked(True); f.addRow(self.tonly)
        self.minvaf = QLineEdit(str(c["dna"]["somatic"]["min_vaf"])); f.addRow("Min VAF (VarScan2)", self.minvaf)
        self.gfilter = QComboBox(); self.gfilter.addItems(["hard", "vqsr"]); f.addRow("Germline filter", self.gfilter)
        self.annot = QCheckBox("Annotate variants (GENCODE consequences, ClinVar, gnomAD AF)"); self.annot.setChecked(True); f.addRow(self.annot)
        self.online = QCheckBox("Online enrichment via MyVariant.info (rsID, CADD, COSMIC)"); f.addRow(self.online)
        left.addWidget(g); left.addStretch()

        g = QGroupBox("Preprocessing (fastp)"); f = QFormLayout(g)
        self.minq = QSpinBox(); self.minq.setRange(0, 40); self.minq.setValue(c["qc"]["fastp"]["qualified_quality_phred"])
        self.minlen = QSpinBox(); self.minlen.setRange(10, 300); self.minlen.setValue(c["qc"]["fastp"]["length_required"])
        f.addRow("Min base quality", self.minq); f.addRow("Min read length", self.minlen)
        right.addWidget(g)

        g = QGroupBox("RNA-seq"); f = QFormLayout(g)
        self.strand = QComboBox(); self.strand.addItems(["auto", "unstranded", "forward", "reverse"]); f.addRow("Strandedness", self.strand)
        self.mapq = QSpinBox(); self.mapq.setRange(0, 60); self.mapq.setValue(c["rna"]["min_mapq"]); f.addRow("Min MAPQ for counting", self.mapq)
        right.addWidget(g)

        g = QGroupBox("Methylation arrays (450K / EPIC / EPICv2)"); f = QFormLayout(g)
        self.norm = QComboBox(); self.norm.addItems(["noob", "funnorm", "quantile", "swan"]); f.addRow("Normalisation", self.norm)
        self.detp = QLineEdit(str(c["methylation"]["detection_p"])); f.addRow("Detection P", self.detp)
        self.mask = QCheckBox("Mask SNP / cross-reactive probes (GRCh38)"); self.mask.setChecked(True); f.addRow(self.mask)
        self.dropxy = QCheckBox("Drop chrX / chrY probes"); f.addRow(self.dropxy)
        right.addWidget(g); right.addStretch()
        return w

    def user_config(self) -> dict:
        callers = [n for n, b in (("mutect2", self.m2), ("varscan2", self.vs)) if b.isChecked()]
        return {
            "mode": [m for m, b in (("germline", self.germline), ("somatic", self.somatic)) if b.isChecked()],
            "threads": self.threads.value(), "max_memory_gb": self.memory.value(),
            "keep_intermediates": self.keep.isChecked(),
            "targets_bed": self.bed.text().strip() or None, "interval_padding": self.padding.value(),
            "qc": {"fastp": {"qualified_quality_phred": self.minq.value(), "length_required": self.minlen.value()}},
            "dna": {"bqsr": self.bqsr.isChecked(), "germline": {"filter": self.gfilter.currentText()},
                    "somatic": {"callers": callers, "tumor_only_allowed": self.tonly.isChecked(),
                                "min_vaf": float(self.minvaf.text())}},
            "annotation": {"enabled": self.annot.isChecked(), "online": self.online.isChecked()},
            "rna": {"strandedness": self.strand.currentText(), "min_mapq": self.mapq.value()},
            "methylation": {"normalization": self.norm.currentText(), "detection_p": float(self.detp.text()),
                            "mask_probes": self.mask.isChecked(), "drop_xy_probes": self.dropxy.isChecked()},
        }

    # ---------------- run ----------------
    def _run_tab(self):
        w = QWidget(); v = QVBoxLayout(w)
        h = QHBoxLayout()
        self.run_btn = QPushButton("▶ Run analysis"); self.run_btn.clicked.connect(self.start)
        self.dry_btn = QPushButton("Preview commands"); self.dry_btn.clicked.connect(lambda: self.start(dry=True))
        self.ref_btn = QPushButton("Install reference data"); self.ref_btn.clicked.connect(self.install_ref)
        self.stop_btn = QPushButton("■ Stop"); self.stop_btn.setEnabled(False); self.stop_btn.clicked.connect(self.stop)
        for b in (self.run_btn, self.dry_btn, self.ref_btn, self.stop_btn):
            h.addWidget(b)
        v.addLayout(h)
        v.addWidget(QLabel("Runs resume automatically from the last completed step if stopped or interrupted."))
        self.log = QPlainTextEdit(); self.log.setReadOnly(True)
        self.log.setFont(QFont("Consolas" if os.name == "nt" else "Monospace", 9))
        v.addWidget(self.log)
        return w

    def _launch(self, args: list[str]):
        if self.proc:
            return
        self.log.clear()
        self.proc = QProcess(self)
        self.proc.setProcessChannelMode(QProcess.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self._read)
        self.proc.finished.connect(self._done)
        cmd = cli_command() + args
        self.log.appendPlainText("$ " + " ".join(cmd))
        self.proc.start(cmd[0], cmd[1:])
        self.stop_btn.setEnabled(True)
        for b in (self.run_btn, self.dry_btn, self.ref_btn):
            b.setEnabled(False)
        self.tabs.setCurrentIndex(2)

    def start(self, dry=False):
        if not self.validate_silent():
            return
        out = Path(self.outdir.text()); out.mkdir(parents=True, exist_ok=True)
        cfgfile = out / "gui_config.yaml"
        cfgfile.write_text(yaml.safe_dump(self.user_config(), sort_keys=False))
        args = ["run", self.current_sheet(), "-o", str(out), "-c", str(cfgfile), "--reference", self.refdir.text()]
        if dry:
            args.append("--dry-run")
        self._launch(args)

    def validate_silent(self) -> bool:
        try:
            samplesheet.load(self.current_sheet())
            return True
        except Exception as e:
            QMessageBox.warning(self, "Samplesheet problems", str(e))
            self.tabs.setCurrentIndex(0)
            return False

    def install_ref(self):
        self._launch(["reference", "--dir", self.refdir.text()])

    def stop(self):
        if self.proc:
            self.proc.kill()

    def _read(self):
        self.log.moveCursor(QTextCursor.End)
        self.log.insertPlainText(bytes(self.proc.readAllStandardOutput()).decode(errors="replace"))
        self.log.moveCursor(QTextCursor.End)

    def _done(self, code, _status):
        self.log.appendPlainText(f"\n=== finished with exit code {code} ===")
        self.proc = None
        self.stop_btn.setEnabled(False)
        for b in (self.run_btn, self.dry_btn, self.ref_btn):
            b.setEnabled(True)


def main():
    app = QApplication(sys.argv)
    app.setApplicationName("OncoMOSAIC")
    from PySide6.QtGui import QIcon
    from importlib import resources
    icon = resources.files("oncomosaic.data").joinpath("icon.png")
    if icon.is_file():
        app.setWindowIcon(QIcon(str(icon)))
    m = Main(); m.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
