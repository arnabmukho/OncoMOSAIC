"""Animated metro-map view of the pipeline.

Each omics layer is a coloured line; steps are stations; inputs and outputs are file badges.
Stations glow yellow while running, turn green when completed and red on failure; a "train"
travels the track into the running station. Stations and files can be dragged (tracks follow),
Ctrl+wheel zooms, double-click on empty canvas restores the layout."""
from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt, QTimer, Signal
from .gui_theme import C, base_rgb
from PySide6.QtGui import QColor, QFont, QLinearGradient, QPainter, QPainterPath, QPainterPathStroker, QPen, QRadialGradient
from PySide6.QtWidgets import QGraphicsItem, QGraphicsObject, QGraphicsScene, QGraphicsView

PENDING, RUNNING, DONE, FAILED = "pending", "running", "done", "failed"
ST_COL = {RUNNING: QColor("#f2b632"), DONE: QColor("#2f9e62"), FAILED: QColor("#d64541")}


def tint_q(c: QColor, k: float) -> QColor:
    br, bg, bb = base_rgb()
    return QColor(int(c.red() + (br - c.red()) * k), int(c.green() + (bg - c.green()) * k), int(c.blue() + (bb - c.blue()) * k))

BASES = ["#2fae6b", "#3a9bdc", "#f2b632", "#ff6b6b"]
BASE_DARK = {"A": "#2f9e62", "C": "#2f7fc4", "G": "#d4920f", "T": "#d64541"}
BASE_OF = {"A": "#7ee0a1", "C": "#8cc8ff", "G": "#ffd166", "T": "#ff8f8f"}
LINES = {  # line id: (colour, legend)
    "DNA": ("#3a9bdc", "Genome: WES · WGS · panels"),
    "RNA": ("#8f63e8", "Transcriptome: total RNA-seq"),
    "METH": ("#e0a526", "Epigenome: 450K · EPIC · EPICv2"),
    "REF": ("#2fae6b", "Reference: GRCh38 · GENCODE v50"),
    "QC": ("#7fb7e6", "Alignment QC: BAM summary statistics"),
}

# stations: id, line, label, x, y, label position ("above"/"below"), task prefixes
STATIONS = [
    ("dqc", "DNA", "FastQC", 170, 150, "above", ("fastqc_",)),
    ("dtrim", "DNA", "fastp", 280, 150, "below", ("fastp_",)),
    ("dalign", "DNA", "BWA-MEM", 390, 150, "above", ("bwa_", "sort_")),
    ("dmd", "DNA", "markdup", 500, 150, "above", ("markdup_",)),
    ("dbqsr", "DNA", "GATK BQSR", 610, 150, "above", ("bqsr_",)),
    ("dgerm", "DNA", "HaplotypeCaller\nDeepVariant · Strelka2", 750, 84, "above",
     ("haplotypecaller_", "germline_filter_", "deepvariant_", "strelka2_germline_")),
    ("dsom", "DNA", "Mutect2 · VarScan2\nStrelka2 · consensus", 750, 216, "below",
     ("mutect2_", "varscan2_", "strelka2_", "consensus_")),
    ("dann", "DNA", "VEP · csq\nClinVar · gnomAD", 880, 150, "above", ("annotate_",)),
    ("dmaf", "DNA", "MAF", 990, 150, "below", ("maf_",)),
    ("donco", "DNA", "oncoplot · TMB\nlollipops", 1100, 150, "above", ("mutation_plots",)),
    ("rqc", "RNA", "FastQC", 170, 340, "above", ("fastqc_",)),
    ("rtrim", "RNA", "fastp", 280, 340, "below", ("fastp_",)),
    ("ralign", "RNA", "HISAT2 · STAR", 420, 340, "below", ("hisat2_", "rnasort_", "star_")),
    ("rcount", "RNA", "featureCounts", 580, 340, "above", ("counts_",)),
    ("rtpm", "RNA", "TPM · FPKM", 740, 340, "below", ("rna_matrices",)),
    ("rdeg", "RNA", "DESeq2 · edgeR\nlimma-voom", 900, 340, "above", ("deg",)),
    ("mread", "METH", "IDAT import", 170, 480, "above", ("methylation_",)),
    ("mqc", "METH", "detection P", 320, 480, "below", ("methylation_",)),
    ("mnorm", "METH", "Noob / Funnorm", 470, 480, "above", ("methylation_",)),
    ("mmask", "METH", "probe masks", 620, 480, "below", ("methylation_",)),
    ("mbeta", "METH", "β · M values", 760, 480, "above", ("methylation_",)),
]
# files: id, label, x, y, line it belongs to
FILES = [
    ("f_fq_dna", "fastq", 40, 150, "DNA"), ("f_vcf", "vcf", 990, 40, "DNA"), ("f_maf", "maf", 1230, 150, "DNA"),
    ("f_bam", "bam", 560, 255, "QC"),
    ("f_fq_rna", "fastq", 40, 340, "RNA"), ("f_deg", "plot", 1040, 340, "RNA"),
    ("f_idat", "idat", 40, 480, "METH"), ("f_beta", "tsv", 900, 480, "METH"),
    ("f_fasta", "fasta", 40, 245, "REF"),
]
# tracks: line, from, to (station or file ids)
TRACKS = [
    ("DNA", "f_fq_dna", "dqc"), ("DNA", "dqc", "dtrim"), ("DNA", "dtrim", "dalign"), ("DNA", "dalign", "dmd"),
    ("DNA", "dmd", "dbqsr"), ("DNA", "dbqsr", "dgerm"), ("DNA", "dbqsr", "dsom"), ("DNA", "dgerm", "dann"),
    ("DNA", "dsom", "dann"), ("DNA", "dann", "f_vcf"), ("DNA", "dann", "dmaf"), ("DNA", "dmaf", "donco"),
    ("DNA", "donco", "f_maf"),
    ("RNA", "f_fq_rna", "rqc"), ("RNA", "rqc", "rtrim"), ("RNA", "rtrim", "ralign"), ("RNA", "ralign", "rcount"),
    ("RNA", "rcount", "rtpm"), ("RNA", "rtpm", "rdeg"), ("RNA", "rdeg", "f_deg"),
    ("METH", "f_idat", "mread"), ("METH", "mread", "mqc"), ("METH", "mqc", "mnorm"), ("METH", "mnorm", "mmask"),
    ("METH", "mmask", "mbeta"), ("METH", "mbeta", "f_beta"),
    ("REF", "f_fasta", "dalign"), ("REF", "f_fasta", "ralign"),
    ("QC", "dbqsr", "f_bam"),
]
R = 12  # station radius


def metro_path(a: QPointF, b: QPointF, bend=18.0) -> QPainterPath:
    """Horizontal run, then a 45° diagonal, then horizontal, with rounded joints."""
    path = QPainterPath(a)
    dx, dy = b.x() - a.x(), b.y() - a.y()
    if abs(dy) < 1:
        path.lineTo(b); return path
    if abs(dx) < 1:                                  # vertical drop (reference line into a station)
        path.lineTo(b); return path
    sx = 1 if dx > 0 else -1
    diag = min(abs(dy), abs(dx) * 0.8)
    run = (abs(dx) - diag) / 2
    p1 = QPointF(a.x() + sx * run, a.y())
    p2 = QPointF(p1.x() + sx * diag, b.y() if diag == abs(dy) else a.y() + math.copysign(diag, dy))
    pts = [a, p1, p2, QPointF(b.x(), p2.y()), b] if p2.y() != b.y() else [a, p1, p2, b]
    for i in range(1, len(pts) - 1):                 # rounded corners
        prev, cur, nxt = pts[i - 1], pts[i], pts[i + 1]
        v1 = QPointF(cur.x() - prev.x(), cur.y() - prev.y()); l1 = math.hypot(v1.x(), v1.y()) or 1
        v2 = QPointF(nxt.x() - cur.x(), nxt.y() - cur.y()); l2 = math.hypot(v2.x(), v2.y()) or 1
        r = min(bend, l1 / 2, l2 / 2)
        path.lineTo(QPointF(cur.x() - v1.x() / l1 * r, cur.y() - v1.y() / l1 * r))
        path.quadTo(cur, QPointF(cur.x() + v2.x() / l2 * r, cur.y() + v2.y() / l2 * r))
    path.lineTo(pts[-1])
    return path


def _now():
    import time
    return time.monotonic()


def rounded_poly(pts, bend=18.0) -> QPainterPath:
    path = QPainterPath(pts[0])
    for i in range(1, len(pts) - 1):
        prev, cur, nxt = pts[i - 1], pts[i], pts[i + 1]
        v1 = QPointF(cur.x() - prev.x(), cur.y() - prev.y()); l1 = math.hypot(v1.x(), v1.y()) or 1
        v2 = QPointF(nxt.x() - cur.x(), nxt.y() - cur.y()); l2 = math.hypot(v2.x(), v2.y()) or 1
        r = min(bend, l1 / 2, l2 / 2)
        path.lineTo(QPointF(cur.x() - v1.x() / l1 * r, cur.y() - v1.y() / l1 * r))
        path.quadTo(cur, QPointF(cur.x() + v2.x() / l2 * r, cur.y() + v2.y() / l2 * r))
    path.lineTo(pts[-1])
    return path


class Track(QGraphicsItem):
    def __init__(self, line, a, b):
        super().__init__()
        self.line, self.a, self.b = line, a, b
        self.colour = C(LINES[line][0])
        self.active = True
        self.train = None                     # 0..1 progress of the animated train, None = idle
        self.setZValue(-1)
        self.path = QPainterPath()
        self.refresh()

    def refresh(self):
        self.prepareGeometryChange()
        a, b = self.a.anchor(out=True), self.b.anchor(out=False)
        if self.line == "REF":                     # reference feeder: run between the lanes, then turn into the aligner
            b = self.b.pos()
            edge = QPointF(b.x(), b.y() + (R + 2 if b.y() > a.y() else -(R + 2)) * -1)
            self.path = rounded_poly([a, QPointF(b.x(), a.y()), edge], 22)
        else:
            self.path = metro_path(a, b)
        self.update()

    def boundingRect(self):
        return self.path.boundingRect().adjusted(-14, -14, 110, 14)

    def shape(self):
        s = QPainterPathStroker(); s.setWidth(12); return s.createStroke(self.path)

    def state(self):
        sa, sb = getattr(self.a, "state", DONE), getattr(self.b, "state", None)
        if sb is None:                              # into a file: lit when the source is done
            return DONE if sa == DONE else PENDING
        if self.line == "REF":
            return DONE if sb in (DONE, RUNNING) else PENDING
        if sb == RUNNING:
            return RUNNING
        return DONE if sb in (DONE, FAILED) and sa in (DONE, None) else PENDING

    def paint(self, p, option, widget=None):
        p.setRenderHint(QPainter.Antialiasing)
        st = self.state()
        base = C(self.colour)
        if not self.active:
            base = C("#e3dccd")
        elif st == PENDING:
            base.setAlpha(70)
        width = 9 if self.line not in ("QC",) else 6
        pen = QPen(base, width, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin)
        if self.line == "REF":
            # reference "cable": green rail with a light core and flowing dashes once it is in use
            p.setPen(QPen(base, 8, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin)); p.setBrush(Qt.NoBrush); p.drawPath(self.path)
            core = C("#ffffff"); core.setAlpha(230 if self.active else 120)
            p.setPen(QPen(core, 2.6, Qt.SolidLine, Qt.RoundCap)); p.drawPath(self.path)
            if self.active and st != PENDING:
                dash = QPen(C(LINES["REF"][0]).darker(120), 2.6, Qt.CustomDashLine, Qt.FlatCap)
                dash.setDashPattern([2.5, 3.5]); dash.setDashOffset(-(_now() * 6) % 6)
                p.setPen(dash); p.drawPath(self.path)
            if self.active:
                tag = getattr(self.b, "label", "")
                txt = "BWA index" if "BWA" in tag else "HISAT2 index" if "HISAT2" in tag else "index"
                end = self.path.pointAtPercent(1.0); y = (end.y() + self.path.pointAtPercent(0).y()) / 2
                f = QFont("Segoe UI"); f.setPointSizeF(7.5); f.setBold(True); p.setFont(f)
                wtag = p.fontMetrics().horizontalAdvance(txt) + 14
                box = QRectF(end.x() + 10, y - 9, wtag, 18)
                p.setPen(QPen(base, 1.2)); p.setBrush(C("#f3fbf6")); p.drawRoundedRect(box, 9, 9)
                p.setPen(C(LINES["REF"][0]).darker(140)); p.drawText(box, Qt.AlignCenter, txt)
            return
        p.setPen(pen); p.setBrush(Qt.NoBrush); p.drawPath(self.path)
        if st == RUNNING and self.train is not None and self.active:
            # lit portion behind the train + glowing train
            n = 40
            lit = QPainterPath(self.path.pointAtPercent(0))
            for i in range(1, n + 1):
                lit.lineTo(self.path.pointAtPercent(min(1.0, self.train * i / n)))
            p.setPen(QPen(C(self.colour), width, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin)); p.drawPath(lit)
            pt = self.path.pointAtPercent(self.train)
            g = QRadialGradient(pt, 16)
            g.setColorAt(0, C(255, 240, 180, 255)); g.setColorAt(0.35, C(242, 182, 50, 220)); g.setColorAt(1, C(242, 182, 50, 0))
            p.setPen(Qt.NoPen); p.setBrush(g); p.drawEllipse(pt, 16, 16)
            p.setBrush(C("white")); p.drawEllipse(pt, 3.5, 3.5)


class Node(QGraphicsObject):
    """Base for draggable map items; notifies tracks when moved."""

    def __init__(self):
        super().__init__()
        self.tracks: list[Track] = []
        self.setFlags(QGraphicsItem.ItemIsMovable | QGraphicsItem.ItemSendsGeometryChanges)
        self.setCursor(Qt.OpenHandCursor)

    def itemChange(self, change, value):
        if change == QGraphicsItem.ItemPositionHasChanged:
            for t in self.tracks:
                t.refresh()
        return super().itemChange(change, value)

    def mousePressEvent(self, e):
        self._press = e.scenePos()
        self.setCursor(Qt.ClosedHandCursor); super().mousePressEvent(e)

    def mouseReleaseEvent(self, e):
        self.setCursor(Qt.OpenHandCursor); super().mouseReleaseEvent(e)
        moved = (e.scenePos() - getattr(self, "_press", e.scenePos())).manhattanLength()
        if moved < 5 and getattr(self, "on_click", None):      # a click, not a drag
            self.on_click(self)


class Station(Node):
    def __init__(self, sid, line, label, where):
        super().__init__()
        self.sid, self.line, self.label, self.where = sid, line, label, where
        self.state = PENDING
        self.active = True
        self.pulse = 0.0
        self.setZValue(2)

    def anchor(self, out=True):
        return self.pos()

    def boundingRect(self):
        return QRectF(-80, -60, 160, 120)

    def set_state(self, st):
        self.state = st
        for t in self.tracks:
            t.update()
        self.update()

    def paint(self, p, option, widget=None):
        p.setRenderHint(QPainter.Antialiasing)
        dim = not self.active
        if getattr(self, "selected", False):
            p.setPen(QPen(C("#3a86c8"), 2.2, Qt.DashLine)); p.setBrush(Qt.NoBrush)
            p.drawEllipse(QPointF(0, 0), R + 9, R + 9)
        if self.state == RUNNING:
            for k, base in ((0, 1.0), (1, 0.5)):
                ph = (self.pulse / (2 * math.pi) + k * 0.5) % 1.0
                rr = R + 4 + ph * 18
                c = C(ST_COL[RUNNING]); c.setAlpha(int(170 * (1 - ph) * base))
                p.setPen(QPen(c, 3)); p.setBrush(Qt.NoBrush); p.drawEllipse(QPointF(0, 0), rr, rr)
        if self.state in (DONE, FAILED, RUNNING):
            glow = QRadialGradient(QPointF(0, 0), R + 12)
            c = C(ST_COL[self.state]); c.setAlpha(110); glow.setColorAt(0.5, c); c.setAlpha(0); glow.setColorAt(1, c)
            p.setPen(Qt.NoPen); p.setBrush(glow); p.drawEllipse(QPointF(0, 0), R + 12, R + 12)
        fill = ST_COL.get(self.state, C("white"))
        p.setPen(QPen(C("#c9c0ad") if dim else C("#14213d"), 3)); p.setBrush(fill if not dim else C("#f4efe4"))
        p.drawEllipse(QPointF(0, 0), R, R)
        p.setPen(QPen(C("white"), 2.4, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
        if self.state == DONE:
            p.drawPolyline([QPointF(-5, 0), QPointF(-1.5, 4), QPointF(5.5, -4)])
        elif self.state == FAILED:
            p.drawLine(QPointF(-4.5, -4.5), QPointF(4.5, 4.5)); p.drawLine(QPointF(4.5, -4.5), QPointF(-4.5, 4.5))
        elif self.state == RUNNING:
            p.setPen(Qt.NoPen); p.setBrush(C("white")); p.drawEllipse(QPointF(0, 0), 3.5, 3.5)
        if self.state == RUNNING and getattr(self, "pct", None) is not None:
            # on the side opposite the label, centred, so it never covers the step name
            chip = QRectF(-22, R + 8, 44, 18) if self.where == "above" else QRectF(-22, -R - 26, 44, 18)
            p.setPen(Qt.NoPen); p.setBrush(ST_COL[RUNNING]); p.drawRoundedRect(chip, 9, 9)
            fc = QFont("Segoe UI"); fc.setPointSizeF(8); fc.setBold(True); p.setFont(fc)
            p.setPen(C("#14213d")); p.drawText(chip, Qt.AlignCenter, f"{int(self.pct)}%")
        f = QFont("Segoe UI"); f.setPointSizeF(9); f.setBold(True); p.setFont(f)
        p.setPen(C("#b9b09d") if dim else C("#1b1f2a"))
        rect = QRectF(-80, -58, 160, 38) if self.where == "above" else QRectF(-80, 20, 160, 38)
        p.drawText(rect, Qt.AlignHCenter | (Qt.AlignBottom if self.where == "above" else Qt.AlignTop), self.label)


class FileBadge(Node):
    """Format-specific file card: coloured gradient tile with a glyph for the data type, a
    format pill, and (on output files) a ring showing how far that omics line has got."""
    def __init__(self, fid, label, line):
        super().__init__()
        self.fid, self.label, self.line = fid, label, line
        self.active = True
        self.pct = None          # 0..100 on output files while a run is active
        self.setZValue(3)

    W, H = 60, 76

    def anchor(self, out=True):
        return self.pos() + QPointF(self.W / 2 if out else -self.W / 2, 0)

    def boundingRect(self):
        return QRectF(-self.W / 2 - 14, -self.H / 2 - 14, self.W + 28, self.H + 40)

    def _glyph(self, p, c, cx, cy):
        dark = c.darker(115)
        p.setPen(Qt.NoPen)
        if self.label == "fastq":            # mini double helix: raw reads come off DNA
            for k in range(2):
                path = QPainterPath()
                for i in range(41):
                    x = cx - 16 + i * 0.8
                    y = cy + 9 * math.sin(i / 40 * 2 * math.pi + k * math.pi)
                    path.moveTo(x, y) if i == 0 else path.lineTo(x, y)
                p.setPen(QPen(c if k == 0 else C(LINES["RNA"][0]), 2.6, Qt.SolidLine, Qt.RoundCap))
                p.setBrush(Qt.NoBrush); p.drawPath(path)
            for i, col in zip(range(1, 8), BASES * 2):
                x = cx - 16 + i * 4
                y = 9 * math.sin(i * 4 / 32 * 2 * math.pi)
                p.setPen(QPen(C(col), 1.8, Qt.SolidLine, Qt.RoundCap))
                p.drawLine(QPointF(x, cy - abs(y) + 1.5), QPointF(x, cy + abs(y) - 1.5))
        elif self.label == "fasta":          # reference sequence
            f = QFont("Consolas"); f.setPointSizeF(10); f.setBold(True); p.setFont(f)
            for r_, row in enumerate(["ACGT", "GATC"]):
                for k, ch in enumerate(row):
                    p.setPen(C(BASE_DARK[ch])); p.drawText(QRectF(cx - 18 + k * 9, cy - 13 + r_ * 13, 9, 13), Qt.AlignCenter, ch)
        elif self.label == "bam":            # coverage curve over stacked reads
            cov = QPainterPath(QPointF(cx - 17, cy - 2))
            cov.cubicTo(cx - 8, cy - 18, cx + 2, cy - 4, cx + 8, cy - 14); cov.quadTo(cx + 13, cy - 18, cx + 17, cy - 2)
            cov.closeSubpath()
            fill = C(c); fill.setAlpha(70); p.setBrush(fill); p.setPen(QPen(c, 1.4)); p.drawPath(cov)
            p.setPen(Qt.NoPen)
            for i, (dx, ln) in enumerate([(-17, 18), (-6, 20), (-13, 15), (2, 15)]):
                p.setBrush(dark if i % 2 == 0 else c); p.drawRoundedRect(QRectF(cx + dx, cy + 1 + i * 4.2, ln, 3), 1.5, 1.5)
        elif self.label == "vcf":            # mutation lollipops on a gene track
            p.setBrush(C("#d7dde6")); p.drawRoundedRect(QRectF(cx - 18, cy + 9, 36, 5), 2.5, 2.5)
            p.setBrush(c); p.drawRoundedRect(QRectF(cx - 8, cy + 8, 13, 7), 2, 2)
            for dx, h, col in [(-12, 12, "#e85d5d"), (-2, 21, "#e85d5d"), (8, 9, "#f2b632"), (14, 16, "#2f9e62")]:
                p.setPen(QPen(C("#8a93a3"), 1.2)); p.drawLine(QPointF(cx + dx, cy + 9), QPointF(cx + dx, cy + 9 - h))
                p.setPen(QPen(C("white"), 1)); p.setBrush(C(col)); p.drawEllipse(QPointF(cx + dx, cy + 9 - h), 3.6, 3.6)
        elif self.label == "tsv":            # expression / beta heat map
            for r_ in range(4):
                for k in range(5):
                    v = ((r_ * 7 + k * 11 + 3) % 10) / 10
                    col = C(c); col.setAlphaF(0.18 + 0.82 * v)
                    p.setBrush(col); p.drawRoundedRect(QRectF(cx - 18 + k * 7.4, cy - 14 + r_ * 7.4, 6.2, 6.2), 1.4, 1.4)
        elif self.label == "maf":            # oncoplot: genes x samples with mutation colours
            cols = ["#2f9e62", "#e85d5d", "#8f63e8", "#f2b632", "#3a9bdc"]
            for r_ in range(4):
                for k in range(6):
                    v = (r_ * 5 + k * 3 + r_ * k) % 7
                    col = C(cols[v % 5]) if v < 4 - r_ // 2 else C("#e3ded2")
                    p.setBrush(col); p.drawRect(QRectF(cx - 18 + k * 6.2, cy - 12 + r_ * 6.6, 5.2, 5.6))
            p.setBrush(c.darker(110))
            for k, hgt in enumerate([5, 9, 4, 11, 6, 8]):
                p.drawRect(QRectF(cx - 18 + k * 6.2, cy - 13.5 - hgt * 0.5, 5.2, hgt * 0.5))
        elif self.label == "plot":           # volcano plot: grey cloud, red up, blue down
            p.setPen(QPen(C("#cfc8b8"), 1)); p.drawLine(QPointF(cx - 19, cy + 13), QPointF(cx + 19, cy + 13))
            p.setPen(Qt.NoPen)
            for i in range(31):
                x = -1 + 2 * i / 30
                for j, k in enumerate((0.35, 0.7, 1.0)):
                    y = x * x * 26 * k + ((i * 7 + j * 3) % 5) * 0.6
                    if y > 27:
                        continue
                    sig = abs(x) > 0.5 and k > 0.5
                    col = (C("#e4572e") if x > 0 else C("#3a86c8")) if sig else C("#c4bdae")
                    p.setBrush(col); p.drawEllipse(QPointF(cx + x * 17, cy + 11 - y), 1.6, 1.6)
        elif self.label == "idat":           # Infinium bead array, two-colour fluorescence
            for r_ in range(4):
                for k in range(5):
                    off = 3.6 if r_ % 2 else 0
                    v = (r_ * 5 + k * 3) % 4
                    col = C("#e8505b") if v == 0 else C("#36b37e") if v == 1 else C("#f2b632") if v == 2 else C("#d8d2c4")
                    g = QRadialGradient(QPointF(cx - 16 + k * 7.6 + off - 0.8, cy - 12 + r_ * 7.2 - 0.8), 3.4)
                    g.setColorAt(0, col.lighter(150)); g.setColorAt(1, col)
                    p.setBrush(g); p.drawEllipse(QPointF(cx - 16 + k * 7.6 + off, cy - 12 + r_ * 7.2), 2.9, 2.9)

    def paint(self, p, option, widget=None):
        p.setRenderHint(QPainter.Antialiasing)
        dim = not self.active
        c = C(LINES[self.line][0]) if not dim else C("#cfc6b3")
        w, h, fold, rad = self.W, self.H, 15, 9
        x0, y0 = -w / 2, -h / 2
        def doc(dx=0, dy=0):
            q = QPainterPath(); q.moveTo(x0 + rad + dx, y0 + dy); q.lineTo(x0 + w - fold + dx, y0 + dy)
            q.lineTo(x0 + w + dx, y0 + fold + dy); q.lineTo(x0 + w + dx, y0 + h - rad + dy)
            q.quadTo(x0 + w + dx, y0 + h + dy, x0 + w - rad + dx, y0 + h + dy); q.lineTo(x0 + rad + dx, y0 + h + dy)
            q.quadTo(x0 + dx, y0 + h + dy, x0 + dx, y0 + h - rad + dy); q.lineTo(x0 + dx, y0 + rad + dy)
            q.quadTo(x0 + dx, y0 + dy, x0 + rad + dx, y0 + dy); return q
        # layered shadow for depth
        for k, a_ in ((6, 18), (3, 30)):
            p.setPen(Qt.NoPen); p.setBrush(C(20, 33, 61, 0 if dim else a_)); p.drawPath(doc(0, k))
        page = doc()
        bg = QLinearGradient(QPointF(0, y0), QPointF(0, y0 + h))
        bg.setColorAt(0, C("#ffffff")); bg.setColorAt(1, tint_q(c, 0.92))
        p.setBrush(bg); p.setPen(QPen(tint_q(c, 0.45), 1.3)); p.drawPath(page)
        # folded corner
        corner = QPainterPath(); corner.moveTo(x0 + w - fold, y0); corner.lineTo(x0 + w - fold, y0 + fold - 4)
        corner.quadTo(x0 + w - fold, y0 + fold, x0 + w - fold + 4, y0 + fold); corner.lineTo(x0 + w, y0 + fold); corner.closeSubpath()
        cg = QLinearGradient(QPointF(x0 + w - fold, y0), QPointF(x0 + w, y0 + fold))
        cg.setColorAt(0, c.lighter(115)); cg.setColorAt(1, c.darker(120))
        p.setPen(Qt.NoPen); p.setBrush(cg); p.drawPath(corner)
        if not dim:
            self._glyph(p, c, 0, y0 + 27)
        # extension band clipped to the page
        p.save(); p.setClipPath(page)
        band = QRectF(x0, y0 + h - 20, w, 20)
        bgr = QLinearGradient(band.topLeft(), band.topRight()); bgr.setColorAt(0, c.darker(110)); bgr.setColorAt(1, c.lighter(110))
        p.setBrush(bgr); p.drawRect(band); p.restore()
        f = QFont("Segoe UI"); f.setPointSizeF(8.5); f.setBold(True); f.setLetterSpacing(QFont.AbsoluteSpacing, 1.2); p.setFont(f)
        p.setPen(C("white")); p.drawText(band, Qt.AlignCenter, self.label.upper())
        # progress ring for output files
        if self.pct and not dim:
            rr = QRectF(x0 - 13, y0 - 13, 28, 28)
            p.setPen(Qt.NoPen); p.setBrush(C("#fffdf8")); p.drawEllipse(rr)
            p.setPen(QPen(C("#e8e0cf"), 3)); p.setBrush(Qt.NoBrush); p.drawEllipse(rr.adjusted(3, 3, -3, -3))
            ring = ST_COL[DONE] if self.pct >= 100 else ST_COL[RUNNING]
            p.setPen(QPen(ring, 3, Qt.SolidLine, Qt.RoundCap)); p.drawArc(rr.adjusted(3, 3, -3, -3), 90 * 16, -int(self.pct * 3.6 * 16))
            f.setPointSizeF(6.5); f.setLetterSpacing(QFont.AbsoluteSpacing, 0); p.setFont(f); p.setPen(C("#14213d"))
            p.drawText(rr, Qt.AlignCenter, f"{int(self.pct)}")


class PipelineGraph(QGraphicsView):
    stepClicked = Signal(str)          # station id

    def __init__(self):
        super().__init__()
        self.setScene(QGraphicsScene(self))
        self.setRenderHints(QPainter.Antialiasing | QPainter.TextAntialiasing | QPainter.SmoothPixmapTransform)
        self.setDragMode(QGraphicsView.ScrollHandDrag)
        self.setViewportUpdateMode(QGraphicsView.FullViewportUpdate)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setFrameShape(QGraphicsView.NoFrame)
        self.setFixedHeight(520)
        self.items_: dict[str, Node] = {}
        self.running = False; self.current = []; self.sample_lane = {}
        self.tracks: list[Track] = []
        self.prefix: dict[str, tuple] = {}
        self.sample_lane: dict[str, str] = {}
        self.current: list[str] = []
        self._build()
        self.timer = QTimer(self); self.timer.timeout.connect(self._tick); self.timer.start(40)

    def _build(self):
        sc = self.scene()
        for sid, line, label, x, y, where, pre in STATIONS:
            s = Station(sid, line, label, where); s.setPos(x, y); s.home = QPointF(x, y)
            s.on_click = lambda st: self.select(st.sid)
            sc.addItem(s); self.items_[sid] = s; self.prefix[sid] = pre
        for fid, label, x, y, line in FILES:
            f = FileBadge(fid, label, line); f.setPos(x, y); f.home = QPointF(x, y)
            sc.addItem(f); self.items_[fid] = f
        for line, a, b in TRACKS:
            t = Track(line, self.items_[a], self.items_[b]); sc.addItem(t); self.tracks.append(t)
            self.items_[a].tracks.append(t); self.items_[b].tracks.append(t)
        self.content = sc.itemsBoundingRect().adjusted(-20, -10, 20, 10)
        sc.setSceneRect(self.content.adjusted(-400, -300, 400, 300))

    def _fit(self):
        self.resetTransform()
        k = min(self.viewport().width() / self.content.width(), self.viewport().height() / self.content.height(), 1.25)
        self.scale(k, k); self.centerOn(self.content.center())

    def resizeEvent(self, e):
        super().resizeEvent(e); self._fit()

    def wheelEvent(self, e):
        if e.modifiers() & Qt.ControlModifier:
            f = 1.15 if e.angleDelta().y() > 0 else 1 / 1.15
            self.scale(f, f)
        else:
            super().wheelEvent(e)

    def mouseDoubleClickEvent(self, e):
        if self.itemAt(e.position().toPoint()) is None:
            for it in self.items_.values():
                it.setPos(it.home)
            self._fit()
        super().mouseDoubleClickEvent(e)

    def drawBackground(self, p, rect):
        p.fillRect(rect, C("#fcfaf5"))
        p.setPen(QPen(C("#ebe4d4"), 1.4))
        step = 24
        x0, y0 = int(rect.left()) - int(rect.left()) % step, int(rect.top()) - int(rect.top()) % step
        p.drawPoints([QPointF(x, y) for x in range(x0, int(rect.right()) + step, step)
                      for y in range(y0, int(rect.bottom()) + step, step)])

    # ---------------- state ----------------
    def reset(self, lanes: set[str], sample_lane: dict[str, str]):
        lanes = lanes or {"DNA", "RNA", "METH"}
        self.sample_lane = sample_lane; self.current = []; self.running = False
        for fid in self.OUT.values():
            if fid in self.items_:
                self.items_[fid].pct = None
        for it in self.items_.values():
            ln = it.line
            it.active = ln in lanes or (ln == "REF" and lanes & {"DNA", "RNA"}) or (ln == "QC" and "DNA" in lanes)
            if isinstance(it, Station):
                it.set_state(PENDING)
            it.update()
        for t in self.tracks:
            t.active = self.items_[t.b.sid if isinstance(t.b, Station) else t.b.fid].active and t.a.active
            t.train = None; t.update()

    def _lane_of(self, task: str):
        if task.startswith(("mutect2_", "varscan2_", "consensus_", "annotate_", "haplotypecaller_", "strelka2_",
                            "deepvariant_", "germline_filter_", "bqsr_", "markdup_", "bwa_", "sort_", "maf_",
                            "mutation_plots")):
            return "DNA"
        if task.startswith(("hisat2_", "rnasort_", "counts_", "rna_matrices", "star_", "deg")):
            return "RNA"
        if task.startswith("methylation_"):
            return "METH"
        for s, ln in sorted(self.sample_lane.items(), key=lambda kv: -len(kv[0])):
            if task.endswith("_" + s):
                return ln
        return None

    def _stations(self):
        return {k: v for k, v in self.items_.items() if isinstance(v, Station)}

    def stations_of(self, task: str) -> list[str]:
        """The map station(s) a pipeline task belongs to (longest matching prefix within its lane)."""
        lane = self._lane_of(task)
        best = {}
        for sid, s_ in self._stations().items():
            if lane is None or s_.line == lane:
                m = max((len(px) for px in self.prefix[sid] if task.startswith(px)), default=0)
                if m:
                    best[sid] = m
        top = max(best.values(), default=0)
        return [sid for sid, m in best.items() if m == top]

    def label_of(self, sid: str) -> str:
        return self._stations()[sid].label.replace("\n", " · ")

    def state_of(self, sid: str) -> str:
        return self._stations()[sid].state

    def select(self, sid: str | None):
        for k, s_ in self._stations().items():
            s_.selected = k == sid; s_.update()
        if sid:
            self.stepClicked.emit(sid)

    def task_started(self, task: str, already_done=False):
        st = self._stations()
        for sid in self.current:
            if st[sid].state == RUNNING:
                st[sid].set_state(DONE)
        hits = self.stations_of(task)
        for sid in hits:
            if st[sid].state != FAILED:
                st[sid].set_state(DONE if already_done else RUNNING)
        self.current = [] if already_done else hits
        self.running = True; self._update_progress()
        for t in self.tracks:
            t.train = 0.0 if (isinstance(t.b, Station) and t.b.sid in self.current and t.line != "REF") else None
            t.update()

    OUT = {"DNA": "f_maf", "RNA": "f_deg", "METH": "f_beta"}

    def _update_progress(self):
        st = self._stations()
        for lane, fid in self.OUT.items():
            mine = [x for x in st.values() if x.line == lane and x.active]
            if not mine:
                continue
            done = sum(1 for x in mine if x.state == DONE)
            run = sum(0.5 for x in mine if x.state == RUNNING)
            pct = 100.0 * (done + run) / len(mine)
            self.items_[fid].pct = pct if self.running else (pct if done else None)
            self.items_[fid].update()
            for x in mine:
                x.pct = pct; x.update()

    def finished(self, ok: bool):
        st = self._stations()
        for sid in self.current:
            st[sid].set_state(DONE if ok else FAILED)
        self.current = []
        self.running = False; self._update_progress()
        for t in self.tracks:
            t.train = None; t.update()

    def _tick(self):
        st = self._stations()
        for sid in self.current:
            st[sid].pulse = (st[sid].pulse + 0.11) % (2 * math.pi); st[sid].update()
        for t in self.tracks:
            if t.train is not None:
                t.train = (t.train + 0.018) % 1.0; t.update()
            elif t.line == "REF" and t.active:
                t.update()

