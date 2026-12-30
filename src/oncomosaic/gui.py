"""OncoMOSAIC desktop application (PySide6). The analysis engine runs as a separate process."""
from __future__ import annotations

import csv
import os
import re
import shutil
import sys
from importlib import resources
from pathlib import Path

import psutil
import yaml
from PySide6.QtCore import QProcess, QProcessEnvironment, QSize, Qt, QTimer, QUrl, Signal
from PySide6.QtGui import QColor, QDesktopServices, QFont, QIcon, QPixmap, QTextCursor
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QButtonGroup, QCheckBox, QComboBox, QFileDialog, QFrame,
                               QGridLayout, QHBoxLayout, QHeaderView, QLabel, QLineEdit,
                               QMainWindow, QMessageBox, QPlainTextEdit, QProgressBar,
                               QPushButton, QScrollArea, QSpinBox, QDoubleSpinBox, QStackedWidget, QTableWidget,
                               QTabWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from . import __version__, samplesheet
from .config import load_config
from .reference import Reference
from .gui_graph import PipelineGraph
from .samplesheet import normalise_assay
from .gui_widgets import AuroraSidebar, GlowCard, Legend, StatTile
from . import gui_theme
from .gui_theme import C

COLS = ["sample", "patient", "type", "assay", "fastq_1", "fastq_2", "idat_prefix", "condition"]

# Palette: ink sidebar, paper workspace; one colour per omics layer (matches the icon)
INK, INK2, PAPER, CARD, LINE = "#14213d", "#1d2d50", "#f6f1e7", "#fffdf8", "#e3dccb"
TEXT, MUTED = "#22252b", "#7a7468"
DNA, RNA, METH = "#3a9bdc", "#8f63e8", "#e0a526"
TUMOR, NORMAL, ACCENT = "#e4572e", "#2a9d8f", "#e4572e"
LAYER = {"WES": DNA, "WGS": DNA, "TARGETED": DNA, "RNA": RNA,
         "METH450K": METH, "METHEPIC": METH, "METHEPICV2": METH, "METH": METH}

QSS = f"""
* {{ font-family: "Segoe UI", "Inter", "Noto Sans", sans-serif; font-size: 10pt; color: {TEXT}; }}
QMainWindow, #workspace {{ background: {PAPER}; }}
#sidebar {{ background: transparent; }}
#sidebar QLabel {{ color: #e9e4d8; }}
#brand {{ font-family: Georgia, "Noto Serif", serif; font-size: 19pt; color: #fffaf0; }}
#tagline {{ color: #9fb0c8; font-size: 8.5pt; }}
#nav {{ background: transparent; border: none; text-align: left; padding: 11px 18px; color: #c9d3e3;
        font-size: 10.5pt; border-left: 3px solid transparent; }}
#nav:hover {{ background: rgba(255,255,255,0.07); color: white; }}
#nav:checked {{ background: rgba(255,255,255,0.12); color: white; border-left: 3px solid #f2b632; font-weight: 600; }}
#sysinfo {{ color: #8a9bb5; font-size: 8.5pt; }}
#title {{ font-family: Georgia, "Noto Serif", serif; font-size: 22pt; color: {INK}; }}
#subtitle {{ color: {MUTED}; font-size: 10pt; }}
#card {{ background: {CARD}; border: 1px solid {LINE}; border-radius: 12px; }}
#cardtitle {{ font-family: Georgia, "Noto Serif", serif; font-size: 13pt; color: {INK}; }}
#hint {{ color: {MUTED}; font-size: 8.5pt; }}
#drop {{ background: #fbf7ee; border: 2px dashed #cbbf9f; border-radius: 14px; }}
#drop[hover="true"] {{ border-color: {ACCENT}; background: #fff3ec; }}
#stat {{ background: {CARD}; border: 1px solid {LINE}; border-radius: 10px; }}
#statnum {{ font-family: Georgia, serif; font-size: 20pt; }}
QPushButton {{ background: {CARD}; border: 1px solid #d5ccb6; border-radius: 8px; padding: 7px 14px; }}
QPushButton:hover {{ border-color: {INK}; }}
QPushButton:disabled {{ color: #b5ad9c; }}
#primary {{ background: {ACCENT}; color: white; border: none; font-weight: 600; padding: 11px 26px;
            font-size: 11pt; border-radius: 10px; }}
#primary:hover {{ background: #cf4a24; }}
#primary:disabled {{ background: #e9b9a8; }}
#ghost {{ background: transparent; border: 1px solid #d5ccb6; }}
QLineEdit, QSpinBox, QComboBox {{ background: #ffffff; border: 1px solid #d9d0bc; border-radius: 7px;
    padding: 6px 8px; min-height: 22px; selection-background-color: {ACCENT}; }}
QSpinBox::up-button, QSpinBox::down-button {{ width: 0; border: none; }}
QComboBox::drop-down {{ border: none; width: 22px; }}
QScrollBar:vertical {{ background: transparent; width: 10px; }}
QScrollBar::handle:vertical {{ background: #d3c9b3; border-radius: 5px; min-height: 30px; }}
QScrollBar::add-line, QScrollBar::sub-line {{ height: 0; }}
QLineEdit:focus, QSpinBox:focus, QComboBox:focus {{ border: 1px solid {INK}; }}
QTableWidget {{ background: {CARD}; border: 1px solid {LINE}; border-radius: 10px; gridline-color: #efe8d9;
    selection-background-color: #f3e3d4; selection-color: {TEXT}; }}
QHeaderView::section {{ background: #f1eadb; border: none; border-bottom: 1px solid {LINE}; padding: 7px;
    font-weight: 600; color: #5d574b; }}
#console {{ background: #10172a; color: #cfe3ff; border-radius: 10px; padding: 10px;
    font-family: "Cascadia Mono", Consolas, "DejaVu Sans Mono", monospace; font-size: 9pt; }}
#chip {{ background: {PAPER}; border: 1px solid {LINE}; border-radius: 13px; padding: 4px 13px; font-size: 9pt; }}
#chip:hover {{ border-color: {DNA}; }}
#chip:checked {{ background: {DNA}; border-color: {DNA}; color: white; font-weight: 600; }}
QTabWidget#logtabs::pane {{ border: none; }}
QTabBar::tab {{ background: transparent; border: none; border-bottom: 2px solid transparent; padding: 6px 14px;
    color: {MUTED}; }}
QTabBar::tab:selected {{ color: {INK}; border-bottom: 2px solid {ACCENT}; font-weight: 600; }}
QProgressBar {{ background: #ebe3d2; border: none; border-radius: 10px; text-align: center; color: #14213d; font-weight: 600; font-size: 12px; }}
QProgressBar::chunk {{ background: qlineargradient(x1:0, y1:0, x2:1, y2:0, stop:0 {DNA}, stop:0.5 {RNA}, stop:1 {METH});
    border-radius: 10px; }}
QScrollArea {{ border: none; background: transparent; }}
QMessageBox, QDialog, QFileDialog {{ background: {PAPER}; }}
QMessageBox QLabel {{ color: {TEXT}; background: transparent; }}
QToolTip {{ background: {CARD}; color: {TEXT}; border: 1px solid {LINE}; padding: 4px 6px; }}
QComboBox QAbstractItemView, QMenu {{ background: {CARD}; color: {TEXT}; border: 1px solid {LINE};
    selection-background-color: {ACCENT}; selection-color: white; }}
#themelabel {{ color: #8a9bb5; font-size: 8pt; letter-spacing: 1px; }}
#theme {{ background: rgba(255,255,255,0.06); border: 1px solid rgba(255,255,255,0.12); color: #c9d3e3;
    padding: 5px 0; border-radius: 0; font-size: 8.5pt; }}
#theme:hover {{ background: rgba(255,255,255,0.12); color: white; }}
#theme:checked {{ background: rgba(242,182,50,0.22); border-color: #f2b632; color: white; font-weight: 600; }}
"""


def cli_command() -> list[str]:
    if getattr(sys, "frozen", False):
        return [str(Path(sys.executable).with_name("oncomosaic-cli" + (".exe" if os.name == "nt" else "")))]
    return [sys.executable, "-m", "oncomosaic.cli"]


def label(text, name=None, wrap=False):
    lb = QLabel(text)
    if name:
        lb.setObjectName(name)
    lb.setWordWrap(wrap)
    return lb


def card(title=None, accent=None, hint=None):
    f = GlowCard(accent or NORMAL)
    v = QVBoxLayout(f); v.setContentsMargins(26, 20, 26, 22); v.setSpacing(10)
    if title:
        v.addWidget(label(title, "cardtitle"))
    if hint:
        v.addWidget(label(hint, "hint", wrap=True))
    return f, v



def num_only(edit, lo: float, hi: float) -> None:
    """Accept only numbers in [lo, hi]; a comma is read as a decimal point."""
    from PySide6.QtCore import QLocale
    from PySide6.QtGui import QDoubleValidator
    v = QDoubleValidator(lo, hi, 6, edit)
    v.setNotation(QDoubleValidator.StandardNotation); v.setLocale(QLocale.c())
    edit.setValidator(v)
    edit.textEdited.connect(lambda t, e=edit: e.setText(t.replace(",", ".")) if "," in t else None)


def num(edit, default: float) -> float:
    try:
        return float(edit.text().replace(",", "."))
    except ValueError:
        return default

class ResponsiveGrid(QWidget):
    """Two columns of cards on wide windows, one column on narrow ones (laptops, 125-150% scaling)."""
    def __init__(self, breakpoint=1080):
        super().__init__()
        self.items, self.bp, self.cols = [], breakpoint, None
        self.g = QGridLayout(self); self.g.setContentsMargins(0, 0, 0, 0); self.g.setSpacing(18)

    def add(self, w, r, c, rs=1, cs=1):
        self.items.append((w, r, c, rs, cs)); self._place(force=True)

    def _place(self, force=False):
        cols = 2 if self.width() >= self.bp else 1
        if cols == self.cols and not force:
            return
        self.cols = cols
        for w, *_ in self.items:
            self.g.removeWidget(w)
        for i, (w, r, c, rs, cs) in enumerate(self.items):
            if cols == 2:
                self.g.addWidget(w, r, c, rs, cs)
            else:
                self.g.addWidget(w, i, 0)
        for k in range(2):
            self.g.setColumnStretch(k, 1 if k < cols else 0)

    def resizeEvent(self, e):
        super().resizeEvent(e); self._place()

    def minimumSizeHint(self):
        from PySide6.QtCore import QSize
        return QSize(min((w.minimumSizeHint().width() for w, *_ in self.items), default=0), 0)


def toggles(*ts, cols=2):
    """Toggle switches laid out in a small grid so cards never overflow."""
    w = QWidget(); g = QGridLayout(w); g.setContentsMargins(0, 0, 0, 0); g.setHorizontalSpacing(14); g.setVerticalSpacing(6)
    for i, t in enumerate(ts):
        g.addWidget(t, i // cols, i % cols)
    g.setColumnStretch(cols, 1)
    return w


def row(lbl, widget, tip=None):
    w = QWidget(); h = QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 0)
    l = QLabel(lbl); l.setMinimumWidth(150)
    if isinstance(widget, (QSpinBox, QDoubleSpinBox)):
        widget.setButtonSymbols(QSpinBox.NoButtons)
    if isinstance(widget, (QSpinBox, QDoubleSpinBox, QLineEdit, QComboBox)):
        widget.setMinimumHeight(36)              # numbers must never be clipped, whatever the DPI
    if tip:
        l.setToolTip(tip); widget.setToolTip(tip)
    h.addWidget(l); h.addWidget(widget, 1)
    return w


class Toggle(QCheckBox):
    """Pill switch with a sliding knob."""

    def __init__(self, text=""):
        super().__init__(text)
        self.setCursor(Qt.PointingHandCursor)

    def sizeHint(self):
        return QSize(38 + 14 + self.fontMetrics().horizontalAdvance(self.text()) + 4, 26)

    def minimumSizeHint(self):
        return self.sizeHint()

    def hitButton(self, pos):
        return self.rect().contains(pos)

    def paintEvent(self, _):
        from PySide6.QtGui import QPainter
        p = QPainter(self); p.setRenderHint(QPainter.Antialiasing)
        w, h = 38, 20; y = (self.height() - h) // 2
        p.setPen(Qt.NoPen)
        p.setBrush(C(NORMAL if self.isChecked() else "#d6cdbb"))
        p.drawRoundedRect(0, y, w, h, h / 2, h / 2)
        p.setBrush(QColor("white"))
        x = w - h + 2 if self.isChecked() else 2
        p.drawEllipse(x, y + 2, h - 4, h - 4)
        p.setPen(C(TEXT if self.isEnabled() else MUTED))
        p.drawText(w + 10, 0, self.width() - w - 10, self.height(), Qt.AlignVCenter | Qt.AlignLeft, self.text())


class DropZone(QFrame):
    dropped = Signal(list)

    def __init__(self):
        super().__init__(); self.setObjectName("drop"); self.setAcceptDrops(True)
        v = QVBoxLayout(self); v.setContentsMargins(20, 22, 20, 22); v.setAlignment(Qt.AlignCenter)
        t = label("Drop FASTQ files, IDAT folders or a samplesheet here", "cardtitle"); t.setAlignment(Qt.AlignCenter)
        s = label("Read pairs (_R1/_R2, _1/_2) are matched automatically. IDAT pairs become methylation samples.",
                  "hint"); s.setAlignment(Qt.AlignCenter)
        v.addWidget(t); v.addWidget(s)

    def _hover(self, on):
        self.setProperty("hover", "true" if on else "false"); self.style().unpolish(self); self.style().polish(self)

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction(); self._hover(True)

    def dragLeaveEvent(self, e):
        self._hover(False)

    def dropEvent(self, e):
        self._hover(False)
        self.dropped.emit([u.toLocalFile() for u in e.mimeData().urls()])


class Main(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("OncoMOSAIC")
        self.resize(1280, 820)
        self.cfg = load_config()
        self.proc: QProcess | None = None
        self.pproc: QProcess | None = None
        self.total_steps = 0; self.planned = 0

        root = QWidget(); h = QHBoxLayout(root); h.setContentsMargins(0, 0, 0, 0); h.setSpacing(0)
        self.setCentralWidget(root)
        h.addWidget(self._sidebar())
        self.pages = QStackedWidget(); self.pages.setObjectName("workspace")
        h.addWidget(self.pages, 1)
        for p in (self._samples_page(), self._analysis_page(), self._run_page(), self._results_page(),
                  self._reference_page()):
            self.pages.addWidget(p)
        self.go(0)

    # ------------------------------------------------------------------ chrome
    def _sidebar(self):
        sb = AuroraSidebar(); sb.setFixedWidth(240)
        v = QVBoxLayout(sb); v.setContentsMargins(0, 26, 0, 18); v.setSpacing(2)
        icon = resources.files("oncomosaic.data").joinpath("icon.png")
        if icon.is_file():
            pic = QLabel(); pic.setAlignment(Qt.AlignHCenter)
            pm = QPixmap(str(icon)); pm.setDevicePixelRatio(1.0)
            pic.setPixmap(pm.scaled(150, 150, Qt.KeepAspectRatio, Qt.SmoothTransformation))
            v.addWidget(pic)
        else:
            v.addWidget(label("OncoMOSAIC", "brand"))
        tl = label("genome · transcriptome · epigenome", "tagline"); tl.setAlignment(Qt.AlignHCenter)
        tl.setContentsMargins(0, 6, 0, 22)
        v.addWidget(tl)
        self.nav = []
        for i, (glyph, text) in enumerate([("◧", "Samples"), ("⚙", "Analysis"), ("▶", "Run"), ("◔", "Results"), ("⛁", "Reference data")]):
            b = QPushButton(f"  {glyph}   {text}"); b.setObjectName("nav"); b.setCheckable(True)
            b.clicked.connect(lambda _=False, i=i: self.go(i))
            v.addWidget(b); self.nav.append(b)
        v.addStretch()
        v.addWidget(self._theme_switch())
        mem = psutil.virtual_memory().total / 2**30
        cores = psutil.cpu_count(logical=False) or os.cpu_count()
        info = label(f"This computer\n{cores} cores · {mem:.0f} GB RAM\n"
                     f"{shutil.disk_usage(Path.home()).free / 2**30:.0f} GB free disk\n\nversion {__version__}",
                     "sysinfo")
        info.setContentsMargins(22, 0, 0, 0)
        v.addWidget(info)
        return sb

    def _theme_switch(self):
        box = QWidget(); bv = QVBoxLayout(box); bv.setContentsMargins(22, 0, 22, 16); bv.setSpacing(6)
        bv.addWidget(label("APPEARANCE", "themelabel"))
        row = QHBoxLayout(); row.setSpacing(0)
        self.theme_btns = {}
        for mode, text in (("light", "☀ Light"), ("dark", "☾ Dark"), ("system", "◐ System")):
            b = QPushButton(text); b.setObjectName("theme"); b.setCheckable(True); b.setCursor(Qt.PointingHandCursor)
            b.clicked.connect(lambda _=False, m=mode: self.set_theme(m))
            row.addWidget(b); self.theme_btns[mode] = b
        self.theme_btns["light"].setStyleSheet("border-top-left-radius: 7px; border-bottom-left-radius: 7px;")
        self.theme_btns["system"].setStyleSheet("border-top-right-radius: 7px; border-bottom-right-radius: 7px;")
        bv.addLayout(row)
        self.theme_btns[gui_theme.saved_mode()].setChecked(True)
        return box

    def set_theme(self, mode):
        gui_theme.save_mode(mode)
        for m, b in self.theme_btns.items():
            b.setChecked(m == mode)
        gui_theme.apply(QApplication.instance(), mode, QSS)
        self.refresh_colours()

    def refresh_colours(self):
        """Re-colour widgets that carry an explicit state colour."""
        if getattr(self, "sel_station", None):
            self._show_station(self.sel_station, self.sel_task)

    def go(self, i):
        self.pages.setCurrentIndex(i)
        for j, b in enumerate(self.nav):
            b.setChecked(i == j)

    def page(self, title, subtitle):
        outer = QWidget(); ov = QVBoxLayout(outer); ov.setContentsMargins(0, 0, 0, 0)
        sc = QScrollArea(); sc.setWidgetResizable(True); ov.addWidget(sc)
        sc.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        body = QWidget(); body.setObjectName("workspace"); sc.setWidget(body)
        v = QVBoxLayout(body); v.setContentsMargins(40, 32, 40, 32); v.setSpacing(18)
        v.addWidget(label(title, "title")); v.addWidget(label(subtitle, "subtitle", wrap=True))
        return outer, v

    # ------------------------------------------------------------------ samples
    def _samples_page(self):
        w, v = self.page("Samples", "List each library once. Tumors are paired with the normal from the same "
                                    "patient automatically, and a tumor without a normal is analysed tumor-only.")
        dz = DropZone(); dz.dropped.connect(self.add_paths); v.addWidget(dz)

        stats = QHBoxLayout(); stats.setSpacing(14); self.stat = {}
        for key, mono, name, col in (("DNA", "DNA", "DNA libraries", DNA), ("RNA", "RNA", "RNA libraries", RNA),
                                     ("METH", "CH₃", "Methylation arrays", METH),
                                     ("PAIRS", "T|N", "Tumor / normal pairs", TUMOR)):
            t = StatTile(mono, name, col); stats.addWidget(t); self.stat[key] = t
        v.addLayout(stats)

        bar = QHBoxLayout()
        tryb = QPushButton("Try example"); tryb.setObjectName("primary"); tryb.clicked.connect(self.try_example)
        tryb.setToolTip("Load a small real dataset: HCC1395 tumor/normal exome (chr22 slice), RNA-seq and two 450K arrays")
        bar.addWidget(tryb)
        for text, fn in (("Open samplesheet…", self.open_sheet), ("Add files…", self.add_files),
                         ("Add row", lambda: self.add_row()), ("Remove selected", self.remove_row)):
            b = QPushButton(text); b.setObjectName("ghost"); b.clicked.connect(fn); bar.addWidget(b)
        bar.addStretch()
        b = QPushButton("Save as…"); b.clicked.connect(self.save_sheet); bar.addWidget(b)
        b = QPushButton("Check samplesheet"); b.clicked.connect(self.validate); bar.addWidget(b)
        v.addLayout(bar)

        self.table = QTableWidget(0, len(COLS)); self.table.setHorizontalHeaderLabels(
            ["Sample", "Patient", "Type", "Assay", "FASTQ R1", "FASTQ R2", "IDAT prefix", "Group (DEG)"])
        self.table.horizontalHeaderItem(7).setToolTip(
            "Optional RNA-seq comparison group, e.g. control / knockdown. Empty: tumor vs normal.")
        hh = self.table.horizontalHeader()
        for c, cw in enumerate((125, 85, 70, 80)):
            hh.setSectionResizeMode(c, QHeaderView.Interactive); self.table.setColumnWidth(c, cw)
        for c in range(4, 7):
            hh.setSectionResizeMode(c, QHeaderView.Stretch)
        hh.setSectionResizeMode(7, QHeaderView.Interactive); self.table.setColumnWidth(7, 110)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setMinimumHeight(260)
        self.table.itemChanged.connect(self._restyle)
        v.addWidget(self.table, 1)
        self.sheet_path = QLineEdit(); self.sheet_path.setPlaceholderText("Not saved yet: a copy is written to the output folder at run time")
        v.addWidget(row("Samplesheet file", self.sheet_path))
        return w

    def _restyle(self, *_):
        self.table.blockSignals(True)
        dna = rna = meth = 0
        tumors, normals = set(), set()
        for r in range(self.table.rowCount()):
            t = self.table.item(r, 2); a = self.table.item(r, 3); p = self.table.item(r, 1)
            typ = (t.text() if t else "").strip().lower(); assay = normalise_assay(a.text() if a else "")
            if t:
                t.setForeground(QColor(TUMOR if typ == "tumor" else NORMAL if typ == "normal" else MUTED))
                t.setFont(QFont(t.font().family(), -1, QFont.DemiBold))
            if a:
                a.setForeground(QColor(LAYER.get("METH" if assay.startswith("METH") else assay, MUTED))); a.setFont(QFont(a.font().family(), -1, QFont.DemiBold))
            dna += assay in ("WES", "WGS", "TARGETED"); rna += assay == "RNA"; meth += assay.startswith("METH")
            key = ((p.text() if p else ""), assay)
            if assay in ("WES", "WGS", "TARGETED"):
                (tumors if typ == "tumor" else normals).add(key)
        self.stat["DNA"].setValue(dna); self.stat["RNA"].setValue(rna)
        self.stat["METH"].setValue(meth); self.stat["PAIRS"].setValue(len(tumors & normals))
        self.table.blockSignals(False)

    def add_row(self, values=None):
        self.table.blockSignals(True)
        r = self.table.rowCount(); self.table.insertRow(r)
        for c, val in enumerate(values or ["", "", "tumor", "WES", "", "", "", ""]):
            self.table.setItem(r, c, QTableWidgetItem(str(val)))
        self.table.blockSignals(False)
        self._restyle()

    def remove_row(self):
        for r in sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True):
            self.table.removeRow(r)
        self._restyle()

    def add_files(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Select FASTQ or IDAT files", "",
                                                "Sequencing / array files (*.fastq.gz *.fq.gz *.fastq *.fq *.idat *.idat.gz)")
        self.add_paths(files)

    def add_paths(self, paths):
        files = []
        for p in paths:
            pp = Path(p)
            if pp.is_dir():
                files += [str(x) for x in sorted(pp.rglob("*")) if x.is_file()]
            elif pp.suffix.lower() in (".csv", ".tsv", ".txt") and len(paths) == 1:
                return self.load_sheet(str(pp))
            else:
                files.append(str(pp))
        fq = sorted(f for f in files if re.search(r"\.(fastq|fq)(\.gz)?$", f, re.I))
        idat = sorted({re.sub(r"_(Grn|Red)\.idat(\.gz)?$", "", f, flags=re.I) for f in files
                       if re.search(r"_(Grn|Red)\.idat(\.gz)?$", f, re.I)})
        groups: dict[str, list[str]] = {}
        for f in fq:
            name = Path(f).name
            key = re.split(r"(_R?[12])(_\d+)?\.(fastq|fq)", name, flags=re.I)[0]
            groups.setdefault(key, []).append(f)
        for key, fs in groups.items():
            typ = "normal" if re.search(r"(normal|_N\b|_N_|BL|germline|blood)", key, re.I) else "tumor"
            assay = "RNA" if re.search(r"rna|transcript", key, re.I) else "WES"
            self.add_row([key, re.split(r"[_-]", key)[0], typ, assay, fs[0], fs[1] if len(fs) > 1 else "", ""])
        for pre in idat:
            n = Path(pre).name
            self.add_row([n, n.split("_")[0], "tumor", "METHEPIC", "", "", pre])

    def try_example(self):
        from . import example
        base = QFileDialog.getExistingDirectory(self, "Where should the example data go? (about 200 MB)",
                                                str(Path(self.outdir.text()).parent))
        if not base:
            return
        try:
            sheet = example.prepare(Path(base) / "OncoMOSAIC_example")
        except Exception as e:  # noqa: BLE001
            QMessageBox.warning(self, "Example data", f"Could not prepare the example data:\n{e}")
            return
        self.load_sheet(str(sheet))
        d = sheet.parent
        if (d / "targets.bed").exists():
            self.bed.setText(str(d / "targets.bed"))
        self.outdir.setText(str(d / "results"))
        QMessageBox.information(self, "Example data loaded",
            f"Real data, reduced for a quick demonstration (copied to {d}):\n\n"
            "• WES: SEQC2 HCC1395 tumor / HCC1395BL normal, chr22 slice, with its target BED\n"
            "• RNA-seq: HCC1395 and HCC1395BL, 100,000 reads each\n"
            "• Methylation: two Illumina 450K arrays (cancer and normal)\n\n"
            "Press Run → Start analysis. The first run downloads the reference genome and the analysis "
            "engines it needs (once). For the fastest demo, keep only the two methylation rows.")

    def open_sheet(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open samplesheet", "", "Samplesheet (*.csv *.tsv *.txt)")
        if p:
            self.load_sheet(p)

    def load_sheet(self, p):
        self.sheet_path.setText(p); self.table.setRowCount(0)
        delim = "\t" if p.lower().endswith((".tsv", ".txt")) else ","
        with open(p, newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter=delim):
                r = {k.strip().lower(): (v or "").strip() for k, v in r.items() if k}
                self.add_row([r.get(c, "") for c in COLS])

    def write_sheet(self, path):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n"); w.writerow(COLS)
            for r in range(self.table.rowCount()):
                w.writerow([(self.table.item(r, c).text() if self.table.item(r, c) else "").strip() for c in range(len(COLS))])

    def save_sheet(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save samplesheet", "samplesheet.csv", "CSV (*.csv)")
        if p:
            self.write_sheet(p); self.sheet_path.setText(p)

    def current_sheet(self):
        if not self.sheet_path.text().strip():
            out = Path(self.outdir.text()); out.mkdir(parents=True, exist_ok=True)
        p = self.sheet_path.text().strip() or str(Path(self.outdir.text()) / "samplesheet.csv")
        self.write_sheet(p)
        return p

    def validate(self, quiet=False):
        try:
            s = samplesheet.load(self.current_sheet())
        except Exception as e:
            QMessageBox.warning(self, "Please fix the samplesheet", str(e)); self.go(0); return False
        if not quiet:
            pairs = s.tumor_normal_pairs()
            QMessageBox.information(self, "Samplesheet looks good",
                f"{len(s.samples)} samples · {sum(1 for _, n in pairs if n)} tumor/normal pairs · "
                f"{sum(1 for _, n in pairs if not n)} tumor-only")
        return True

    # ------------------------------------------------------------------ analysis
    def _analysis_page(self):
        c = self.cfg
        w, v = self.page("Analysis", "The defaults follow community best practice. Change only what your "
                                     "study design needs. Every setting is saved with the results.")
        grid = ResponsiveGrid(); v.addWidget(grid)

        f, l = card("General", NORMAL)
        self.outdir = QLineEdit(str(default_results()))
        l.addWidget(row("Results folder", self._with_browse(self.outdir, True)))
        self.threads = QSpinBox(); self.threads.setRange(1, 256); self.threads.setValue(c["threads"])
        self.memory = QSpinBox(); self.memory.setRange(2, 2048); self.memory.setValue(c["max_memory_gb"]); self.memory.setSuffix(" GB")
        l.addWidget(row("CPU threads", self.threads)); l.addWidget(row("Memory limit", self.memory))
        self.keep = Toggle("Keep intermediate files"); l.addWidget(self.keep)
        l.addWidget(label("Intermediates are deleted as soon as they are used, which keeps disk use low.", "hint", True))
        grid.add(f, 0, 0)

        f, l = card("Genome: WES · WGS · panels", DNA)
        self.germline = Toggle("Germline"); self.germline.setChecked(True)
        self.somatic = Toggle("Somatic"); self.somatic.setChecked(True)
        l.addWidget(row("Variant calling", toggles(self.germline, self.somatic)))
        self.bed = QLineEdit(); self.bed.setPlaceholderText("optional: capture kit or panel BED")
        l.addWidget(row("Target regions", self._with_browse(self.bed)))
        self.padding = QSpinBox(); self.padding.setRange(0, 5000); self.padding.setValue(c["interval_padding"]); self.padding.setSuffix(" bp")
        l.addWidget(row("Padding", self.padding))
        self.m2 = Toggle("Mutect2"); self.m2.setChecked(True); self.vs = Toggle("VarScan2"); self.vs.setChecked(True)
        self.sk = Toggle("Strelka2 ᴸ")
        l.addWidget(row("Somatic callers", toggles(self.m2, self.vs, self.sk),
                        "Variants called by two or more callers form the consensus set used for the MAF"))
        self.hc = Toggle("HaplotypeCaller"); self.hc.setChecked(True)
        self.dv = Toggle("DeepVariant ᴸ"); self.skg = Toggle("Strelka2 ᴸ")
        l.addWidget(row("Germline callers", toggles(self.hc, self.dv, self.skg)))
        self.minvaf = QLineEdit(str(c["dna"]["somatic"]["min_vaf"])); num_only(self.minvaf, 0, 1); l.addWidget(row("Minimum VAF", self.minvaf))
        self.bqsr = Toggle("Base quality recalibration"); self.bqsr.setChecked(c["dna"]["bqsr"]); l.addWidget(self.bqsr)
        self.tonly = Toggle("Allow tumor-only calling"); self.tonly.setChecked(True); l.addWidget(self.tonly)
        self.annot = Toggle("Annotate variants, build MAF and oncoplot"); self.annot.setChecked(True); l.addWidget(self.annot)
        self.engine = QComboBox(); self.engine.addItems(["bcftools csq (built in)", "Ensembl VEP ᴸ"])
        l.addWidget(row("Annotation engine", self.engine))
        self.top = QSpinBox(); self.top.setRange(5, 100); self.top.setValue(c.get("mutations", {}).get("oncoplot_top", 20))
        l.addWidget(row("Oncoplot genes", self.top))
        l.addWidget(label("ᴸ Linux tool: runs natively on Linux and through WSL2 on Windows, downloaded automatically the "
                          "first time it is selected. No Docker or other software needed.", "hint", True))
        if sys.platform.startswith("win"):
            self.wsl_btn = QPushButton("Set up WSL2 for Linux tools")
            self.wsl_btn.setToolTip("Uses your existing WSL Linux (Ubuntu, Debian, ...) if you have one, and only "
                                    "unpacks STAR, Strelka2 and VEP into the data folder. Without WSL2, Windows asks "
                                    "for administrator rights to turn it on.")
            self.wsl_btn.clicked.connect(lambda: self._launch(["setup", "--wsl"]))
            l.addWidget(self.wsl_btn, 0, Qt.AlignLeft)
        self.online = Toggle("Online rsID · CADD · COSMIC"); self.online.setToolTip("Looks up final variants on MyVariant.info; needs internet"); l.addWidget(self.online)
        grid.add(f, 0, 1, 2, 1)

        f, l = card("Transcriptome: RNA-seq", RNA)
        self.strand = QComboBox(); self.strand.addItems(["auto", "unstranded", "forward", "reverse"])
        l.addWidget(row("Library strandedness", self.strand))
        self.mapq = QSpinBox(); self.mapq.setRange(0, 60); self.mapq.setValue(c["rna"]["min_mapq"])
        l.addWidget(row("Minimum MAPQ", self.mapq))
        self.aligner = QComboBox(); self.aligner.addItems(["HISAT2 (8 GB RAM)", "STAR two-pass ᴸ (32 GB RAM)"])
        l.addWidget(row("Aligner", self.aligner))
        self.deseq = Toggle("DESeq2"); self.edger = Toggle("edgeR"); self.limma = Toggle("limma-voom")
        for t in (self.deseq, self.edger, self.limma):
            t.setChecked(True)
        l.addWidget(row("Differential expression", toggles(self.deseq, self.edger, self.limma),
                        "Groups come from the samplesheet 'condition' column, else tumor vs normal"))
        g = c["rna"]["deg"]
        self.degref = QLineEdit(g["reference_group"]); l.addWidget(row("Reference group", self.degref))
        self.fdr = QLineEdit(str(g["fdr"])); num_only(self.fdr, 0, 1); l.addWidget(row("FDR", self.fdr))
        self.lfc = QLineEdit(str(g["min_abs_log2fc"])); num_only(self.lfc, 0, 20); l.addWidget(row("Min |log2 FC|", self.lfc))
        l.addWidget(label("Outputs: counts, TPM, FPKM; DEG tables, volcano, MA, PCA and heatmaps.", "hint", True))
        grid.add(f, 1, 0)

        f, l = card("Epigenome: 450K · EPIC · EPICv2", METH)
        self.norm = QComboBox(); self.norm.addItems(["noob", "funnorm", "quantile", "swan"]); l.addWidget(row("Normalisation", self.norm))
        self.detp = QLineEdit(str(c["methylation"]["detection_p"])); num_only(self.detp, 0, 1); l.addWidget(row("Detection P", self.detp))
        self.mask = Toggle("Mask SNP and cross-reactive probes"); self.mask.setChecked(True); l.addWidget(self.mask)
        self.dropxy = Toggle("Remove chrX / chrY probes"); l.addWidget(self.dropxy)
        grid.add(f, 2, 0)

        f, l = card("Read preprocessing", TUMOR)
        self.minq = QSpinBox(); self.minq.setRange(0, 40); self.minq.setValue(c["qc"]["fastp"]["qualified_quality_phred"])
        self.minlen = QSpinBox(); self.minlen.setRange(10, 300); self.minlen.setValue(c["qc"]["fastp"]["length_required"])
        l.addWidget(row("Base quality ≥", self.minq)); l.addWidget(row("Read length ≥", self.minlen))
        grid.add(f, 2, 1)
        v.addStretch()
        return w

    def _with_browse(self, edit, folder=False):
        w = QWidget(); h = QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 0)
        b = QPushButton("Browse"); b.setObjectName("ghost")

        def pick():
            p = QFileDialog.getExistingDirectory(self, "Choose folder") if folder else \
                QFileDialog.getOpenFileName(self, "Choose file", "", "BED (*.bed *.bed.gz *.txt);;All files (*)")[0]
            if p:
                edit.setText(p)
        b.clicked.connect(pick); h.addWidget(edit, 1); h.addWidget(b)
        return w

    def user_config(self):
        return {
            "mode": [m for m, b in (("germline", self.germline), ("somatic", self.somatic)) if b.isChecked()],
            "threads": self.threads.value(), "max_memory_gb": self.memory.value(),
            "keep_intermediates": self.keep.isChecked(),
            "targets_bed": self.bed.text().strip() or None, "interval_padding": self.padding.value(),
            "qc": {"fastp": {"qualified_quality_phred": self.minq.value(), "length_required": self.minlen.value()}},
            "dna": {"bqsr": self.bqsr.isChecked(),
                    "germline": {"filter": "hard",
                                 "callers": [n for n, b in (("haplotypecaller", self.hc), ("deepvariant", self.dv),
                                                            ("strelka2", self.skg)) if b.isChecked()] or ["haplotypecaller"]},
                    "somatic": {"callers": [n for n, b in (("mutect2", self.m2), ("varscan2", self.vs),
                                                           ("strelka2", self.sk)) if b.isChecked()] or ["mutect2"],
                                "tumor_only_allowed": self.tonly.isChecked(), "min_vaf": num(self.minvaf, 0.05)}},
            "annotation": {"enabled": self.annot.isChecked(), "online": self.online.isChecked(),
                           "engine": "vep" if self.engine.currentIndex() == 1 else "csq"},
            "mutations": {"oncoplot_top": self.top.value()},
            "rna": {"strandedness": self.strand.currentText(), "min_mapq": self.mapq.value(),
                    "aligner": "star" if self.aligner.currentIndex() == 1 else "hisat2",
                    "deg": {"enabled": any(t.isChecked() for t in (self.deseq, self.edger, self.limma)),
                            "methods": [n for n, t in (("deseq2", self.deseq), ("edger", self.edger), ("limma", self.limma))
                                        if t.isChecked()] or ["edger"],
                            "reference_group": self.degref.text().strip() or "normal",
                            "fdr": num(self.fdr, 0.05), "min_abs_log2fc": num(self.lfc, 1.0)}},
            "methylation": {"normalization": self.norm.currentText(), "detection_p": num(self.detp, 0.01),
                            "mask_probes": self.mask.isChecked(), "drop_xy_probes": self.dropxy.isChecked()},
        }

    # ------------------------------------------------------------------ run
    def _run_page(self):
        w, v = self.page("Run", "If you stop a run or it is interrupted, starting it again skips every "
                                "completed step.")
        top = QHBoxLayout()
        self.run_btn = QPushButton("Start analysis"); self.run_btn.setObjectName("primary"); self.run_btn.clicked.connect(self.start)
        self.stop_btn = QPushButton("Stop"); self.stop_btn.setEnabled(False); self.stop_btn.clicked.connect(self.stop)
        top.addWidget(self.run_btn); top.addWidget(self.stop_btn); top.addStretch()
        self.status = label("Ready.", "subtitle"); top.addWidget(self.status)
        v.addLayout(top)
        self.progress = QProgressBar(); self.progress.setFixedHeight(20); self.progress.setFormat("overall %p%"); self.progress.setTextVisible(True); self.progress.setAlignment(Qt.AlignCenter); v.addWidget(self.progress)
        f, l = card()
        hl = QHBoxLayout(); hl.addWidget(label("Pipeline", "cardtitle")); hl.addStretch(); hl.addWidget(Legend())
        l.addLayout(hl)
        l.addWidget(label("Click a step to see what it ran · drag steps to rearrange · Ctrl + scroll to zoom · "
                          "double-click the canvas to reset", "hint"))
        self.pmap = PipelineGraph(); l.addWidget(self.pmap)
        self.pmap.stepClicked.connect(self._station_clicked)
        v.addWidget(f)
        # step details: whatever step is picked on the map (follows the running step automatically)
        f, l = card()
        hd = QHBoxLayout(); hd.setSpacing(10)
        self.dot = QLabel(); self.dot.setFixedSize(14, 14)
        self.detail_title = label("Step details", "cardtitle")
        self.state_chip = QLabel(""); self.state_chip.setObjectName("statechip"); self.state_chip.hide()
        self.open_log_btn = QPushButton("Open log file"); self.open_log_btn.setObjectName("ghost")
        self.open_log_btn.clicked.connect(self._open_step_log); self.open_log_btn.hide()
        hd.addWidget(self.dot); hd.addWidget(self.detail_title); hd.addWidget(self.state_chip); hd.addStretch()
        hd.addWidget(self.open_log_btn)
        l.addLayout(hd)
        self.detail_hint = label("Click any step on the map to see the exact commands it ran and their output. "
                                 "During a run, the running step is shown here live.", "hint", wrap=True)
        l.addWidget(self.detail_hint)
        self.chip_row = QHBoxLayout(); self.chip_row.setSpacing(6); self.chip_row.addStretch()
        l.addLayout(self.chip_row)
        self.chip_group = QButtonGroup(self); self.chip_group.setExclusive(True)
        self.detail = QPlainTextEdit(); self.detail.setObjectName("console"); self.detail.setReadOnly(True)
        self.detail.setMinimumHeight(240); self.detail.hide()
        l.addWidget(self.detail)
        v.addWidget(f)
        self.sel_station, self.sel_task, self.follow = None, None, True
        self.task_order, self.task_state = [], {}
        self.live = QTimer(self); self.live.timeout.connect(self._refresh_detail); self.live.start(1500)

        # full log, and a preview of the planned commands (the preview changes nothing)
        f, l = card()
        lh = QHBoxLayout()
        lh.addWidget(label("Log and commands", "cardtitle")); lh.addStretch()
        self.dry_btn = QPushButton("Preview commands"); self.dry_btn.setObjectName("ghost")
        self.dry_btn.setToolTip("List every command the current settings would run. Nothing is run or written.")
        self.dry_btn.clicked.connect(self.preview)
        self.log_btn = QPushButton("▸ Show"); self.log_btn.setObjectName("ghost")
        self.log_btn.setCheckable(True); self.log_btn.toggled.connect(self._toggle_log)
        lh.addWidget(self.dry_btn); lh.addWidget(self.log_btn)
        l.addLayout(lh)
        l.addWidget(label("The full run log, and the planned commands for the current settings.", "hint"))
        self.logtabs = QTabWidget(); self.logtabs.setObjectName("logtabs"); self.logtabs.hide()
        self.log = QPlainTextEdit(); self.log.setObjectName("console"); self.log.setReadOnly(True)
        self.plan = QPlainTextEdit(); self.plan.setObjectName("console"); self.plan.setReadOnly(True)
        self.plan.setPlaceholderText("Press “Preview commands” to list what the current settings would run.")
        for w_ in (self.log, self.plan):
            w_.setMinimumHeight(280)
        self.logtabs.addTab(self.log, "Run log"); self.logtabs.addTab(self.plan, "Planned commands")
        l.addWidget(self.logtabs)
        v.addWidget(f)
        v.addStretch()
        return w

    def _toggle_log(self, on):
        self.logtabs.setVisible(on)
        self.log_btn.setText("▾ Hide" if on else "▸ Show")

    # ---------------- step details ----------------
    def _task_label(self, name: str) -> str:
        samples = sorted((self.table.item(r, 0).text().strip() for r in range(self.table.rowCount())
                          if self.table.item(r, 0)), key=len, reverse=True)
        for sm in samples:
            if sm and sm in name:
                rest = name[name.index(sm):].replace("_vs_", " vs ").replace(".filtered", "")
                return rest.replace(".", " · ")
        return name.replace("_", " ")

    def _tasks_for(self, sid):
        names = list(self.task_order)
        logs = Path(self.outdir.text()) / "logs"
        if logs.is_dir():                         # steps of an earlier run in this results folder
            names += sorted(p.stem for p in logs.glob("*.log") if p.stem not in names)
        return [n for n in names if sid in self.pmap.stations_of(n)]

    def _station_clicked(self, sid):
        self.follow = False                       # the user chose a step: stop following the running one
        self._show_station(sid)

    def _show_station(self, sid, task=None):
        self.sel_station = sid
        tasks = self._tasks_for(sid)
        st = self.pmap.state_of(sid)
        col = {"running": "#f2b632", "done": "#2f9e62", "failed": "#d64541"}.get(st, "#b9b4a8")
        txt = {"running": "running", "done": "completed", "failed": "failed"}.get(st, "waiting")
        self.dot.setStyleSheet(f"background: {col}; border-radius: 7px;")
        self.detail_title.setText(self.pmap.label_of(sid))
        self.state_chip.setText(txt); self.state_chip.show()
        self.state_chip.setStyleSheet(f"background: {col}; color: white; border-radius: 9px; padding: 2px 10px;"
                                      " font-weight: 600; font-size: 8.5pt;")
        for b in self.chip_group.buttons():           # remove the previous step's job chips right away
            self.chip_group.removeButton(b); self.chip_row.removeWidget(b)
            b.hide(); b.setParent(None); b.deleteLater()
        if len(tasks) > 1:                            # one chip per job (sample / pair); none for a single job
            for i, t in enumerate(tasks):
                b = QPushButton(self._task_label(t)); b.setObjectName("chip"); b.setCheckable(True)
                b.setProperty("task", t)
                b.clicked.connect(lambda _=False, t=t: self._show_task(t))
                self.chip_group.addButton(b); self.chip_row.insertWidget(i, b)
        if not tasks:
            self.sel_task = None
            self.detail_hint.setText("This step has not started yet. Its commands and output appear here once it runs; "
                                     "use “Preview commands” below to see what it will run.")
            self.detail.hide(); self.open_log_btn.hide()
            return
        pick = task if task in tasks else (self.sel_task if self.sel_task in tasks else tasks[-1])
        self.detail_hint.setText(f"{len(tasks)} jobs in this step, one per sample or pair. Pick one to see its "
                                 "commands and output." if len(tasks) > 1 else
                                 f"Commands and output of {self._task_label(pick)}.")
        self._show_task(pick)

    def _show_task(self, t):
        self.sel_task = t
        for b in self.chip_group.buttons():
            b.setChecked(b.property("task") == t)
        self.detail.show(); self.open_log_btn.show()
        self._refresh_detail(force=True)

    def _refresh_detail(self, force=False):
        t = self.sel_task
        if not t or (not force and self.task_state.get(t) != "running"):
            return
        f = Path(self.outdir.text()) / "logs" / f"{t}.log"
        if f.exists():
            txt = f.read_text(encoding="utf-8", errors="replace")[-200_000:] or "(no output yet)"
        else:
            txt = "No log yet: this job has not started."
        bar = self.detail.verticalScrollBar(); at_end = bar.value() >= bar.maximum() - 4
        if txt != self.detail.toPlainText():
            self.detail.setPlainText(txt)
            if at_end or force:
                bar.setValue(bar.maximum())

    def _open_step_log(self):
        if self.sel_task:
            f = Path(self.outdir.text()) / "logs" / f"{self.sel_task}.log"
            if f.exists():
                QDesktopServices.openUrl(QUrl.fromLocalFile(str(f)))

    # ------------------------------------------------------------------ results
    def _results_page(self):
        from .gui_results import ResultsBrowser
        from .tools import find
        w, v = self.page("Results", "Every output of the run in one place: the HTML report, plots, DEG and "
                                    "mutation tables, MAF, VCF, alignments, reads and logs.")
        top = QHBoxLayout()
        b = QPushButton("Open results folder…"); b.setObjectName("ghost"); b.clicked.connect(self._pick_results)
        top.addStretch(); top.addWidget(b); v.addLayout(top)
        try:
            st = find("samtools")
        except FileNotFoundError:
            st = "samtools"
        self.results = ResultsBrowser(st); self.results.setMinimumHeight(640)
        v.addWidget(self.results, 1)
        return w

    def _pick_results(self):
        d = QFileDialog.getExistingDirectory(self, "Results folder", self.outdir.text())
        if d:
            self.results.open(d)

    def _launch(self, args, page=2):
        if self.proc:
            return
        self.log.clear(); self.progress.setValue(0); self.total_steps = 0
        self.planned = 0; self.finished_steps = 0
        self.task_order, self.task_state, self.follow = [], {}, True
        self.sel_station = self.sel_task = None; self.pmap.select(None)
        lanes, smap = set(), {}
        for r in range(self.table.rowCount()):
            a = (self.table.item(r, 3).text() if self.table.item(r, 3) else "").upper()
            ln = "DNA" if a in ("WES", "WGS", "TARGETED") else "RNA" if a == "RNA" else "METH" if a.startswith("METH") or a in ("450K", "EPIC", "EPICV2", "850K") else None
            if ln:
                lanes.add(ln); smap[self.table.item(r, 0).text().strip()] = ln
        self.pmap.reset(lanes, smap)
        self.proc = QProcess(self); self.proc.setProcessChannelMode(QProcess.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self._read); self.proc.finished.connect(self._done)
        env = QProcessEnvironment.systemEnvironment()
        if args and args[0] in ("setup", "reference"):
            env.insert("ONCOMOSAIC_HOME", str(self.data_folder()))
        self.proc.setProcessEnvironment(env)
        cmd = cli_command() + args
        self.proc.start(cmd[0], cmd[1:])
        self.status.setText("Running…")
        self.stop_btn.setEnabled(True)
        for b in (self.run_btn, self.dry_btn, self.ref_btn):
            b.setEnabled(False)
        self.go(page)

    def data_folder(self) -> Path:
        from .config import home_for
        d = self.datadir.text().strip() if hasattr(self, "datadir") else ""
        return Path(d) if d else home_for(Path(self.outdir.text()))

    def _run_args(self, settings_dir: Path):
        out = Path(self.outdir.text())
        settings_dir.mkdir(parents=True, exist_ok=True)
        cfgfile = settings_dir / "analysis_settings.yaml"
        cfgfile.write_text(yaml.safe_dump(self.user_config(), sort_keys=False))
        args = ["run", self.sheet_path.text(), "-o", str(out), "-c", str(cfgfile)]
        if self.datadir.text().strip():
            args += ["--data-dir", self.datadir.text().strip()]
        return args

    def start(self):
        if not self.validate(quiet=True):
            return
        out = Path(self.outdir.text()); out.mkdir(parents=True, exist_ok=True)
        args = self._run_args(out)
        sheet = out / "samplesheet.csv"
        if Path(self.sheet_path.text()).resolve() != sheet.resolve():
            self.write_sheet(str(sheet))
        self._launch(args)

    def preview(self):
        """List the commands the current settings would run. Runs nothing, writes no results, logs or map state."""
        if self.proc or getattr(self, "pproc", None):
            return
        if not self.validate(quiet=True):
            return
        import tempfile
        out = Path(self.outdir.text())
        made = [d for d in (out, out / "tmp", out / "logs") if not d.exists()]   # remove again afterwards
        out.mkdir(parents=True, exist_ok=True)                    # stay on the drive the user chose
        self._pdir = Path(tempfile.mkdtemp(prefix=".preview-", dir=out))
        args = self._run_args(self._pdir) + ["--dry-run"]
        self.plan.setPlainText("Working out the commands for the current settings…\n")
        self.log_btn.setChecked(True); self.logtabs.setCurrentWidget(self.plan)
        self.dry_btn.setEnabled(False)
        self.pproc = QProcess(self); self.pproc.setProcessChannelMode(QProcess.MergedChannels)

        def done(code, _status):
            txt = bytes(self.pproc.readAll()).decode(errors="replace")
            keep = [re.sub(r"^\S+ \S+ INFO ", "", ln) for ln in txt.splitlines()
                    if " would run " in ln or "    $ " in ln or "(python)" in ln or "skip (done)" in ln
                    or " ERROR " in ln or " WARNING " in ln]
            n = sum(" would run " in ln for ln in txt.splitlines())
            head = (f"Planned commands for the current settings: {n} step(s) still to run. Nothing was run or written.\n\n"
                    if code == 0 else f"The preview stopped (exit code {code}):\n\n")
            self.plan.setPlainText(head + "\n".join(keep if code == 0 else txt.splitlines()[-40:]))
            self.pproc = None; self.dry_btn.setEnabled(self.proc is None)
            import shutil
            shutil.rmtree(self._pdir, ignore_errors=True)
            for d in reversed(made):                              # only empty folders the preview itself created
                try:
                    d.rmdir()
                except OSError:
                    pass

        self.pproc.finished.connect(done)
        cmd = cli_command() + args
        self.pproc.start(cmd[0], cmd[1:])

    def stop(self):
        if self.proc:
            self.proc.kill()

    def _mark(self, task, state):
        if task not in self.task_state:
            self.task_order.append(task)
        self.task_state[task] = state

    def _read(self):
        chunk = bytes(self.proc.readAllStandardOutput()).decode(errors="replace")
        self.log.moveCursor(QTextCursor.End); self.log.insertPlainText(chunk); self.log.moveCursor(QTextCursor.End)
        for line in chunk.splitlines():
            m = re.search(r"INFO plan (\d+) tasks", line)
            if m:
                self.planned = int(m.group(1))
            m = re.search(r"INFO (run|skip \(done\)) (\S+)", line)
            if m:
                done, task = m.group(1) != "run", m.group(2)
                for t, st in self.task_state.items():
                    if st == "running":
                        self.task_state[t] = "done"
                self._mark(task, "done" if done else "running")
                self.pmap.task_started(task, already_done=done)
                self.total_steps += 1
                if self.planned:
                    self.progress.setValue(int(100 * (self.total_steps - (0 if done else 1)) / self.planned))
                if not done:
                    self.status.setText(f"Running: {self._task_label(task)}  ·  step {self.total_steps} of "
                                        f"{self.planned or '?'}")
                    if self.follow:                       # show the running job live
                        hits = self.pmap.stations_of(task)
                        if hits:
                            self.pmap.select(None)
                            for s_ in self.pmap._stations().values():
                                s_.selected = s_.sid == hits[0]; s_.update()
                            self._show_station(hits[0], task)
                elif self.sel_station:
                    self._show_station(self.sel_station, self.sel_task)
            elif ("first use: downloading" in line or "installing reference pack" in line
                  or "known sites ready" in line or "Linux tools:" in line):
                msg = line.split("INFO", 1)[-1].strip()
                self.status.setText("⛁  " + msg[0].upper() + msg[1:] + "  (one time)")

    def _done(self, code, _status):
        ok = code == 0
        for t, st in self.task_state.items():
            if st == "running":
                self.task_state[t] = "done" if ok else "failed"
        self.progress.setValue(100 if ok else self.progress.value())
        self.status.setText("Finished. Results are in the results folder." if ok else f"Stopped (exit code {code}). The failed step is shown below.")
        self.pmap.finished(ok)
        if hasattr(self, "results"):
            self.results.open(self.outdir.text())
        failed = [t for t, st in self.task_state.items() if st == "failed"]
        if failed:                                   # open the failed job straight away
            hits = self.pmap.stations_of(failed[-1])
            if hits:
                self.pmap.select(None)
                for s_ in self.pmap._stations().values():
                    s_.selected = s_.sid == hits[0]; s_.update()
                self._show_station(hits[0], failed[-1])
        elif not ok:
            self.log_btn.setChecked(True); self.logtabs.setCurrentWidget(self.log)
        elif self.sel_station:
            self._show_station(self.sel_station, self.sel_task)
        self.proc = None; self.stop_btn.setEnabled(False)
        for b in (self.run_btn, self.dry_btn, self.ref_btn):
            b.setEnabled(True)

    # ------------------------------------------------------------------ reference
    def _reference_page(self):
        w, v = self.page("Reference data", "GRCh38 with GENCODE v50. Only the packs your samples need are "
                                           "downloaded, once, and every file is checked against a checksum. "
                                           "Panel and exome runs with a BED file fetch only their target regions.")
        f, l = card("Location", NORMAL)
        from . import settings
        self.datadir = QLineEdit(settings.get("data_dir", "") or "")
        self.datadir.setPlaceholderText("Automatic: on the same drive as the results folder")
        self.datadir.editingFinished.connect(lambda: settings.put("data_dir", self.datadir.text().strip()))
        l.addWidget(row("Data folder", self._with_browse(self.datadir, True)))
        l.addWidget(label("Reference genome, analysis engines and Linux tools are kept here, once, and shared by "
                          "every run. Temporary files always stay inside each results folder. Leave it empty to "
                          "keep everything on the drive you choose for the results.", "hint", True))
        v.addWidget(f)
        packs = [("core", "Genome FASTA and GENCODE annotation", "~1 GB", "DNA · RNA", DNA),
                 ("bwa", "BWA-MEM alignment index", "~5 GB", "DNA", DNA),
                 ("hisat2", "HISAT2 spliced-alignment index", "~4 GB", "RNA", RNA),
                 ("knownsites", "dbSNP, Mills, gnomAD AF, panel of normals, ClinVar", "~5 GB", "WGS (BED runs fetch only regions)", DNA)]
        self.pack_boxes = {}
        grid = QGridLayout(); grid.setSpacing(14); v.addLayout(grid)
        for i, (key, desc, size, used, col) in enumerate(packs):
            nice = {"core": "Genome & annotation", "bwa": "DNA alignment index", "hisat2": "RNA alignment index",
                    "knownsites": "Variant databases"}[key]
            f, l = card(nice, col, f"{desc}\n{size} · needed for {used}")
            cb = Toggle("Install"); cb.setChecked(key != "knownsites"); l.addWidget(cb)
            self.pack_boxes[key] = cb
            grid.addWidget(f, i // 2, i % 2)
        bar = QHBoxLayout()
        self.ref_btn = QPushButton("Download selected packs"); self.ref_btn.setObjectName("primary")
        self.ref_btn.clicked.connect(self.install_ref); bar.addWidget(self.ref_btn); bar.addStretch()
        v.addLayout(bar); v.addStretch()
        return w

    def install_ref(self):
        packs = [k for k, b in self.pack_boxes.items() if b.isChecked()]
        if packs:
            self._launch(["reference", "--packs", ",".join(packs)])


def default_results() -> Path:
    """Windows: the fixed drive with the most free space (not automatically C:)."""
    home = Path.home() / "OncoMOSAIC_results"
    if not sys.platform.startswith("win"):
        return home
    import shutil
    import string
    best, free = home, shutil.disk_usage(home.anchor).free
    for letter in string.ascii_uppercase[2:]:
        root = Path(f"{letter}:\\")
        try:
            import ctypes
            if ctypes.windll.kernel32.GetDriveTypeW(str(root)) != 3:      # fixed disks only
                continue
            f = shutil.disk_usage(root).free
        except OSError:
            continue
        if f > free * 1.2:
            best, free = root / "OncoMOSAIC_results", f
    return best


def main():
    selftest = "--selftest" in sys.argv
    if selftest:
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = QApplication(sys.argv)
    app.setApplicationName("OncoMOSAIC")
    app.setStyle("Fusion")
    gui_theme.apply(app, gui_theme.saved_mode(), QSS)
    try:   # follow the OS when the user picked "System"
        app.styleHints().colorSchemeChanged.connect(
            lambda *_: gui_theme.apply(app, "system", QSS) if gui_theme.saved_mode() == "system" else None)
    except Exception:
        pass
    icon = resources.files("oncomosaic.data").joinpath("icon.png")
    if icon.is_file():
        app.setWindowIcon(QIcon(str(icon)))
    m = Main(); m.show()
    if selftest:                       # CI check: build every page, paint, exit
        for mode in ("dark", "light"):
            gui_theme.apply(app, mode, QSS)
            for i in range(4):
                m.go(i); app.processEvents()
        ok = not m.grab().isNull()
        print("GUI selftest", "OK" if ok else "FAILED")
        sys.exit(0 if ok else 1)
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
