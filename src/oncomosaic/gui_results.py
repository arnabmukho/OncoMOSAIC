"""Results browser: every output of a run, viewable inside the app.

Left: the results folder as a tree, grouped by what biologists look for (Report, Plots, Tables,
Variants, Alignments, Reads, Logs). Right: a viewer chosen by file type:
  PNG/JPG/SVG   zoomable image
  TSV/CSV/MAF   sortable, filterable table (first 50,000 rows; Open externally for more)
  VCF(.gz)      variant table with INFO/FORMAT split out
  FASTQ(.gz)    reads with coloured bases and per-base quality, plus quick stats
  BAM           region browser: coverage track and stacked reads (samtools view), flagstat
  HTML          report (rendered; Open in browser for the full page)
  LOG/TXT       text with the commands that produced it
"""
from __future__ import annotations

import gzip
import os
import re
import subprocess
from pathlib import Path

from PySide6.QtCore import QAbstractTableModel, QModelIndex, QRectF, QSortFilterProxyModel, Qt, QUrl
from PySide6.QtGui import QDesktopServices, QFont, QPainter, QPen, QPixmap
from PySide6.QtWidgets import (QFrame, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QPlainTextEdit, QPushButton,
                               QScrollArea, QSplitter, QStackedWidget, QTableView, QTextBrowser, QTreeWidget,
                               QTreeWidgetItem, QVBoxLayout, QWidget)

from .gui_theme import C

MAX_ROWS = 50_000
BASE_COL = {"A": "#2f9e62", "C": "#2f7fc4", "G": "#d4920f", "T": "#d64541", "N": "#9a9488"}

GROUPS = [  # (title, glyph, predicate)
    ("Report", "★", lambda p: p.suffix.lower() in (".html", ".htm")),
    ("Plots", "◔", lambda p: p.suffix.lower() in (".png", ".jpg", ".jpeg", ".svg")),
    ("Mutations (MAF)", "✦", lambda p: p.suffix.lower() == ".maf"),
    ("Variants (VCF)", "◆", lambda p: p.name.endswith((".vcf.gz", ".vcf"))),
    ("Tables", "▦", lambda p: p.suffix.lower() in (".tsv", ".csv") or p.name.endswith(".tsv.gz")),
    ("Alignments (BAM)", "≡", lambda p: p.suffix.lower() in (".bam", ".cram")),
    ("Reads (FASTQ)", "≈", lambda p: re.search(r"\.(fq|fastq)(\.gz)?$", p.name.lower()) is not None),
    ("Summaries", "ℹ", lambda p: p.suffix.lower() in (".txt", ".json") and not p.name.endswith(".done")),
    ("Logs and commands", "›_", lambda p: p.suffix.lower() == ".log"),
]
SKIP = (".done", ".tbi", ".bai", ".csi", ".fai", ".idx")


def _open_text(p: Path):
    return gzip.open(p, "rt", errors="replace") if p.suffix == ".gz" else open(p, errors="replace")


# ------------------------------------------------------------------ table model
class Table(QAbstractTableModel):
    def __init__(self, header, rows):
        super().__init__()
        self.h, self.r = header, rows

    def rowCount(self, _=QModelIndex()):
        return len(self.r)

    def columnCount(self, _=QModelIndex()):
        return len(self.h)

    def data(self, i, role=Qt.DisplayRole):
        if role in (Qt.DisplayRole, Qt.ToolTipRole):
            row = self.r[i.row()]
            return row[i.column()] if i.column() < len(row) else ""
        if role == Qt.UserRole:                      # numeric-aware sorting
            v = self.data(i)
            try:
                return float(v)
            except (TypeError, ValueError):
                return v or ""
        return None

    def headerData(self, s, o, role=Qt.DisplayRole):
        if role == Qt.DisplayRole:
            return self.h[s] if o == Qt.Horizontal else str(s + 1)
        return None


def read_table(p: Path):
    rows, header, truncated = [], None, False
    delim = "," if p.suffix.lower() == ".csv" else "\t"
    with _open_text(p) as fh:
        for line in fh:
            if line.startswith("#") and header is None and p.suffix.lower() == ".maf":
                continue
            f = line.rstrip("\n").split(delim)
            if header is None:
                header = f
                continue
            rows.append(f)
            if len(rows) >= MAX_ROWS:
                truncated = True
                break
    return header or [], rows, truncated


def read_vcf(p: Path):
    header, rows, truncated = [], [], False
    with _open_text(p) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                header = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "GENE", "CONSEQUENCE", "INFO"] + \
                    [f"{s} ({'/'.join(['GT', 'AD', 'DP'])})" for s in f[9:]]
                continue
            info = f[7]
            gene = cons = ""
            m = re.search(r"(?:^|;)B?CSQ=([^;]+)", info)
            if m:
                parts = m.group(1).split(",")[0].split("|")
                if "BCSQ=" in info:
                    cons, gene = (parts + ["", ""])[:2]
                else:
                    cons = parts[1] if len(parts) > 1 else ""
                    gene = parts[3] if len(parts) > 3 else ""
            keys = f[8].split(":") if len(f) > 8 else []
            samples = []
            for s in f[9:]:
                d = dict(zip(keys, s.split(":")))
                samples.append(" ".join(d.get(k, ".") for k in ("GT", "AD", "DP")))
            rows.append(f[:7] + [gene, cons, info[:300]] + samples)
            if len(rows) >= MAX_ROWS:
                truncated = True
                break
    return header, rows, truncated


class TableView(QWidget):
    def __init__(self):
        super().__init__()
        v = QVBoxLayout(self); v.setContentsMargins(0, 0, 0, 0)
        top = QHBoxLayout()
        self.filter = QLineEdit(); self.filter.setPlaceholderText("Filter rows (gene, sample, any text)…")
        self.info = QLabel(); self.info.setObjectName("hint")
        top.addWidget(self.filter, 1); top.addWidget(self.info)
        v.addLayout(top)
        self.view = QTableView(); self.view.setSortingEnabled(True); self.view.setAlternatingRowColors(True)
        self.view.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.view.verticalHeader().setDefaultSectionSize(24)
        v.addWidget(self.view, 1)
        self.proxy = QSortFilterProxyModel(); self.proxy.setFilterKeyColumn(-1)
        self.proxy.setFilterCaseSensitivity(Qt.CaseInsensitive); self.proxy.setSortRole(Qt.UserRole)
        self.view.setModel(self.proxy)
        self.filter.textChanged.connect(self.proxy.setFilterFixedString)

    def show_rows(self, header, rows, truncated):
        self.proxy.setSourceModel(Table(header, rows))
        self.view.resizeColumnsToContents()
        for c in range(len(header)):
            if self.view.columnWidth(c) > 320:
                self.view.setColumnWidth(c, 320)
        self.info.setText(f"{len(rows):,} rows" + (f" (first {MAX_ROWS:,} shown)" if truncated else ""))


# ------------------------------------------------------------------ image
class ImageView(QScrollArea):
    def __init__(self):
        super().__init__()
        self.setWidgetResizable(False); self.setAlignment(Qt.AlignCenter)
        self.lbl = QLabel(); self.lbl.setAlignment(Qt.AlignCenter); self.setWidget(self.lbl)
        self.pm = QPixmap(); self.k = 0.0

    def show_image(self, p: Path):
        self.pm = QPixmap(str(p)); self.k = 0.0; self._apply()

    def _apply(self):
        if self.pm.isNull():
            self.lbl.setText("Cannot display this image."); self.lbl.adjustSize(); return
        if self.k == 0.0:                      # fit to width
            k = min(1.0, (self.viewport().width() - 10) / self.pm.width())
        else:
            k = self.k
        self.lbl.setPixmap(self.pm.scaled(int(self.pm.width() * k), int(self.pm.height() * k),
                                          Qt.KeepAspectRatio, Qt.SmoothTransformation))
        self.lbl.adjustSize()

    def wheelEvent(self, e):
        if e.modifiers() & Qt.ControlModifier:
            cur = self.k or min(1.0, (self.viewport().width() - 10) / max(1, self.pm.width()))
            self.k = max(0.1, min(4.0, cur * (1.15 if e.angleDelta().y() > 0 else 1 / 1.15)))
            self._apply()
        else:
            super().wheelEvent(e)

    def resizeEvent(self, e):
        super().resizeEvent(e)
        if self.k == 0.0:
            self._apply()


# ------------------------------------------------------------------ FASTQ
class FastqView(QWidget):
    def __init__(self):
        super().__init__()
        v = QVBoxLayout(self); v.setContentsMargins(0, 0, 0, 0)
        self.stats = QLabel(); self.stats.setObjectName("subtitle"); self.stats.setWordWrap(True)
        v.addWidget(self.stats)
        self.text = QTextBrowser(); self.text.setFont(QFont("Consolas", 9)); v.addWidget(self.text, 1)

    def show_fastq(self, p: Path, n=200):
        reads, gc, bases, qsum, lens = [], 0, 0, 0, []
        with _open_text(p) as fh:
            while len(reads) < 2000:
                h = fh.readline()
                if not h:
                    break
                s, _, q = fh.readline().strip(), fh.readline(), fh.readline().strip()
                reads.append((h.strip(), s, q))
                gc += s.count("G") + s.count("C"); bases += len(s); lens.append(len(s))
                qsum += sum(ord(c) - 33 for c in q)
        if not reads:
            self.stats.setText("Empty file."); self.text.clear(); return
        size = p.stat().st_size / 2**20
        self.stats.setText(f"<b>{p.name}</b> · {size:,.1f} MB · from the first {len(reads):,} reads: "
                           f"mean length {sum(lens) / len(lens):.0f} bp (min {min(lens)}, max {max(lens)}) · "
                           f"GC {100 * gc / max(1, bases):.1f}% · mean base quality Q{qsum / max(1, bases):.1f}")
        html = ["<div style='font-family:Consolas,monospace;font-size:9pt;line-height:135%'>"]
        for h, s, q in reads[:n]:
            html.append(f"<div style='color:#8a8272'>{h[:120]}</div><div>")
            for b, c in zip(s, q):
                qv = ord(c) - 33
                op = "1" if qv >= 30 else "0.75" if qv >= 20 else "0.4"
                html.append(f"<span style='color:{BASE_COL.get(b, '#9a9488')};opacity:{op}' title='Q{qv}'>{b}</span>")
            bar = "".join("█" if ord(c) - 33 >= 30 else "▆" if ord(c) - 33 >= 20 else "▂" for c in q)
            html.append(f"</div><div style='color:#c9bfa8;font-size:6pt'>{bar}</div><br>")
        html.append("</div>")
        self.text.setHtml("".join(html))


# ------------------------------------------------------------------ BAM
class ReadTrack(QWidget):
    """Coverage histogram + packed reads for a small region (IGV-style, simplified)."""

    def __init__(self):
        super().__init__()
        self.reads, self.cov, self.start, self.end = [], [], 0, 1
        self.setMinimumHeight(420)

    def set_data(self, start, end, reads):
        self.start, self.end, self.reads = start, end, reads
        cov = [0] * (end - start + 1)
        for pos, ln, rev, mm in reads:
            for x in range(max(pos, start), min(pos + ln, end + 1)):
                cov[x - start] += 1
        self.cov = cov
        rows = []                                    # greedy packing
        self.packed = []
        for r in sorted(reads):
            for i, last in enumerate(rows):
                if r[0] > last + 2:
                    rows[i] = r[0] + r[1]; self.packed.append((i, r)); break
            else:
                rows.append(r[0] + r[1]); self.packed.append((len(rows) - 1, r))
        self.setMinimumHeight(140 + 7 * (len(rows) + 1))
        self.update()

    def paintEvent(self, _):
        p = QPainter(self); p.setRenderHint(QPainter.Antialiasing, False)
        w = self.width() - 20; span = max(1, self.end - self.start + 1)
        sx = lambda pos: 10 + (pos - self.start) * w / span
        p.fillRect(self.rect(), C("#fcfaf5"))
        p.setPen(C("#5c5647")); p.setFont(QFont("Segoe UI", 8))
        p.drawText(10, 14, f"{self.start:,}"); p.drawText(self.width() - 90, 14, f"{self.end:,}")
        mx = max(self.cov) if self.cov else 1
        p.drawText(10, 30, f"coverage (max {mx})")
        for i, c in enumerate(self.cov):
            h = 70 * c / max(1, mx)
            p.fillRect(QRectF(sx(self.start + i), 110 - h, max(1.0, w / span), h), C("#8fb3d9"))
        for row, (pos, ln, rev, mm) in getattr(self, "packed", []):
            y = 124 + row * 7
            col = C("#e8a8a0") if rev else C("#a7c4e6")
            p.fillRect(QRectF(sx(pos), y, max(1.0, ln * w / span), 5), col)
            for x, b in mm:
                p.fillRect(QRectF(sx(x), y, max(1.5, w / span), 5), C(BASE_COL.get(b, "#333333")))


class BamView(QWidget):
    def __init__(self, samtools):
        super().__init__()
        self.samtools = samtools
        v = QVBoxLayout(self); v.setContentsMargins(0, 0, 0, 0)
        top = QHBoxLayout()
        self.region = QLineEdit(); self.region.setPlaceholderText("chr7:140753300-140753400  or a gene region")
        go = QPushButton("Show region"); go.clicked.connect(self.load_region)
        self.region.returnPressed.connect(self.load_region)
        top.addWidget(QLabel("Region")); top.addWidget(self.region, 1); top.addWidget(go)
        v.addLayout(top)
        self.summary = QLabel(); self.summary.setObjectName("hint"); self.summary.setWordWrap(True)
        v.addWidget(self.summary)
        sc = QScrollArea(); sc.setWidgetResizable(True); self.track = ReadTrack(); sc.setWidget(self.track)
        v.addWidget(sc, 1)
        self.text = QPlainTextEdit(); self.text.setReadOnly(True); self.text.setObjectName("console")
        self.text.setMaximumHeight(150); v.addWidget(self.text)
        self.path = None

    def _run(self, *args) -> str:
        try:
            return subprocess.run([self.samtools, *map(str, args)], capture_output=True, text=True, timeout=60,
                                  creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).stdout
        except Exception as e:                     # noqa: BLE001 - shown to the user
            return f"samtools failed: {e}"

    def show_bam(self, p: Path):
        self.path = p
        flag = self._run("flagstat", p)
        idx = [l.split("\t") for l in self._run("idxstats", p).splitlines() if l]
        mapped = [(c, int(m)) for c, ln, m, u in idx if c != "*" and m.isdigit() and int(m) > 0]
        self.summary.setText(" · ".join(l for l in flag.splitlines()[:7]) or "No index found (run samtools index).")
        self.text.setPlainText(flag)
        if not self.region.text() and mapped:
            c = max(mapped, key=lambda x: x[1])[0]
            first = self._run("view", p, c).split("\n", 1)[0].split("\t")
            if len(first) > 3:
                pos = int(first[3]); self.region.setText(f"{c}:{pos}-{pos + 300}")
        if self.region.text():
            self.load_region()

    def load_region(self):
        if not self.path:
            return
        m = re.match(r"^\s*(\S+):([\d,]+)-([\d,]+)\s*$", self.region.text())
        if not m:
            self.summary.setText("Region must look like chr7:140753300-140753400"); return
        c, a, b = m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))
        b = min(b, a + 5000)
        reads = []
        for line in self._run("view", "-F", "0xF04", self.path, f"{c}:{a}-{b}").splitlines()[:4000]:
            f = line.split("\t")
            if len(f) < 10:
                continue
            pos, flag, cig, seq = int(f[3]), int(f[1]), f[5], f[9]
            ln = sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", cig))
            md = next((x[5:] for x in f[11:] if x.startswith("MD:Z:")), "")
            mm, x = [], pos
            for num, alt in re.findall(r"(\d+)([A-Z]|\^[A-Z]+)?", md):  # mismatch positions from MD
                x += int(num)
                if alt and not alt.startswith("^"):
                    mm.append((x, "N")); x += 1
                elif alt:
                    x += len(alt) - 1
            reads.append((pos, ln, bool(flag & 16), mm))
        self.track.set_data(a, b, reads)
        self.text.setPlainText(f"{len(reads)} reads in {c}:{a:,}-{b:,} (primary, mapped, not duplicates)\n")


# ------------------------------------------------------------------ browser
class ResultsBrowser(QWidget):
    def __init__(self, samtools_path: str):
        super().__init__()
        self.root: Path | None = None
        v = QVBoxLayout(self); v.setContentsMargins(0, 0, 0, 0); v.setSpacing(10)
        bar = QHBoxLayout()
        self.where = QLabel("No results folder yet. Run an analysis or open a folder."); self.where.setObjectName("subtitle")
        self.refresh_btn = QPushButton("Refresh"); self.refresh_btn.clicked.connect(lambda: self.open(self.root))
        self.ext_btn = QPushButton("Open externally"); self.ext_btn.clicked.connect(self.open_external)
        self.folder_btn = QPushButton("Show in folder"); self.folder_btn.clicked.connect(self.open_folder)
        bar.addWidget(self.where, 1); bar.addWidget(self.refresh_btn); bar.addWidget(self.folder_btn); bar.addWidget(self.ext_btn)
        v.addLayout(bar)
        split = QSplitter(); v.addWidget(split, 1)
        self.tree = QTreeWidget(); self.tree.setHeaderHidden(True); self.tree.setMinimumWidth(300)
        self.tree.itemSelectionChanged.connect(self._picked)
        split.addWidget(self.tree)
        right = QFrame(); right.setObjectName("viewer"); rv = QVBoxLayout(right); rv.setContentsMargins(14, 10, 14, 10)
        self.title = QLabel(""); self.title.setObjectName("cardtitle"); rv.addWidget(self.title)
        self.stack = QStackedWidget(); rv.addWidget(self.stack, 1)
        self.empty = QLabel("Pick a file on the left: plots, tables, variants, MAF, reads, alignments, "
                            "reports and logs all open here.")
        self.empty.setAlignment(Qt.AlignCenter); self.empty.setWordWrap(True); self.empty.setObjectName("hint")
        self.image, self.table, self.fastq = ImageView(), TableView(), FastqView()
        self.bam = BamView(samtools_path)
        self.html = QTextBrowser(); self.html.setOpenExternalLinks(True)
        self.text = QPlainTextEdit(); self.text.setReadOnly(True); self.text.setObjectName("console")
        for wdg in (self.empty, self.image, self.table, self.fastq, self.bam, self.html, self.text):
            self.stack.addWidget(wdg)
        split.addWidget(right); split.setStretchFactor(1, 1); split.setSizes([320, 900])
        self.current: Path | None = None

    def open(self, root):
        if not root:
            return
        self.root = Path(root)
        self.tree.clear()
        if not self.root.exists():
            self.where.setText(f"{self.root} does not exist yet."); return
        self.where.setText(str(self.root))
        files = [p for p in self.root.rglob("*") if p.is_file() and not p.name.endswith(SKIP)
                 and "work" not in p.relative_to(self.root).parts[:1] and "tmp" not in p.relative_to(self.root).parts]
        for title, glyph, pred in GROUPS:
            mine = sorted((p for p in files if pred(p)), key=lambda p: str(p.relative_to(self.root)))
            if not mine:
                continue
            g = QTreeWidgetItem([f"{glyph}  {title}  ({len(mine)})"]); g.setFlags(g.flags() & ~Qt.ItemIsSelectable)
            f = g.font(0); f.setBold(True); g.setFont(0, f)
            self.tree.addTopLevelItem(g)
            for p in mine:
                rel = p.relative_to(self.root)
                it = QTreeWidgetItem([str(rel).replace(os.sep, " / ")]); it.setData(0, Qt.UserRole, str(p))
                it.setToolTip(0, str(p)); g.addChild(it)
            g.setExpanded(title in ("Report", "Plots", "Mutations (MAF)"))

    def _picked(self):
        items = self.tree.selectedItems()
        if not items or not items[0].data(0, Qt.UserRole):
            return
        self.show_file(Path(items[0].data(0, Qt.UserRole)))

    def show_file(self, p: Path):
        self.current = p
        size = p.stat().st_size
        self.title.setText(f"{p.name}   ·   {size / 2**20:,.2f} MB" if size > 2**20 else f"{p.name}   ·   {size / 1024:,.1f} KB")
        n = p.name.lower()
        try:
            if n.endswith((".png", ".jpg", ".jpeg", ".svg")):
                self.image.show_image(p); self.stack.setCurrentWidget(self.image)
            elif n.endswith((".vcf.gz", ".vcf")):
                self.table.show_rows(*read_vcf(p)); self.stack.setCurrentWidget(self.table)
            elif n.endswith((".tsv", ".csv", ".maf", ".tsv.gz")):
                self.table.show_rows(*read_table(p)); self.stack.setCurrentWidget(self.table)
            elif re.search(r"\.(fq|fastq)(\.gz)?$", n):
                self.fastq.show_fastq(p); self.stack.setCurrentWidget(self.fastq)
            elif n.endswith((".bam", ".cram")):
                self.bam.region.clear(); self.bam.show_bam(p); self.stack.setCurrentWidget(self.bam)
            elif n.endswith((".html", ".htm")):
                self.html.setSource(QUrl.fromLocalFile(str(p))); self.stack.setCurrentWidget(self.html)
            else:
                with _open_text(p) as fh:
                    self.text.setPlainText(fh.read(2_000_000))
                self.stack.setCurrentWidget(self.text)
        except Exception as e:                      # noqa: BLE001
            self.text.setPlainText(f"Could not open {p}:\n{e}"); self.stack.setCurrentWidget(self.text)

    def open_external(self):
        if self.current:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.current)))

    def open_folder(self):
        target = self.current.parent if self.current else self.root
        if target:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(target)))
