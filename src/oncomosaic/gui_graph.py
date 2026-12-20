"""Animated metro-map view of the pipeline.

Each omics layer is a coloured line; steps are stations; inputs and outputs are file badges.
Stations glow yellow while running, turn green when completed and red on failure; a "train"
travels the track into the running station. Stations and files can be dragged (tracks follow),
Ctrl+wheel zooms, double-click on empty canvas restores the layout."""
from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt, QTimer
from PySide6.QtGui import QColor, QFont, QPainter, QPainterPath, QPainterPathStroker, QPen, QRadialGradient
from PySide6.QtWidgets import QGraphicsItem, QGraphicsObject, QGraphicsScene, QGraphicsView

PENDING, RUNNING, DONE, FAILED = "pending", "running", "done", "failed"
ST_COL = {RUNNING: QColor("#f2b632"), DONE: QColor("#2f9e62"), FAILED: QColor("#d64541")}
INK = QColor("#14213d")
LINES = {  # line id: (colour, legend)
    "DNA": ("#3a9bdc", "Genome: WES · WGS · panels"),
    "RNA": ("#8f63e8", "Transcriptome: total RNA-seq"),
    "METH": ("#e0a526", "Epigenome: 450K · EPIC · EPICv2"),
    "REF": ("#2fae6b", "Reference: GRCh38 · GENCODE v50"),
    "QC": ("#7fb7e6", "Alignment summary statistics"),
}

# stations: id, line, label, x, y, label position ("above"/"below"), task prefixes
STATIONS = [
    ("dqc", "DNA", "FastQC", 170, 150, "above", ("fastqc_",)),
    ("dtrim", "DNA", "fastp", 280, 150, "below", ("fastp_",)),
    ("dalign", "DNA", "BWA-MEM", 400, 150, "below", ("bwa_", "sort_")),
    ("dmd", "DNA", "markdup", 510, 150, "above", ("markdup_",)),
    ("dbqsr", "DNA", "GATK BQSR", 620, 150, "above", ("bqsr_",)),
    ("dgerm", "DNA", "HaplotypeCaller", 760, 90, "above", ("haplotypecaller_", "germline_filter_")),
    ("dsom", "DNA", "Mutect2 · VarScan2", 760, 210, "below", ("mutect2_", "varscan2_", "consensus_")),
    ("dann", "DNA", "bcftools csq", 900, 150, "above", ("annotate_",)),
    ("rqc", "RNA", "FastQC", 170, 330, "above", ("fastqc_",)),
    ("rtrim", "RNA", "fastp", 280, 330, "below", ("fastp_",)),
    ("ralign", "RNA", "HISAT2", 430, 330, "below", ("hisat2_", "rnasort_")),
    ("rcount", "RNA", "featureCounts", 600, 330, "above", ("counts_",)),
    ("rtpm", "RNA", "TPM · FPKM", 760, 330, "below", ("rna_matrices",)),
    ("mread", "METH", "IDAT import", 170, 460, "above", ("methylation_",)),
    ("mqc", "METH", "detection P", 320, 460, "below", ("methylation_",)),
    ("mnorm", "METH", "Noob / Funnorm", 470, 460, "above", ("methylation_",)),
    ("mmask", "METH", "probe masks", 620, 460, "below", ("methylation_",)),
    ("mbeta", "METH", "β · M values", 760, 460, "above", ("methylation_",)),
]
# files: id, label, x, y, line it belongs to
FILES = [
    ("f_fq_dna", "fastq", 40, 150, "DNA"), ("f_vcf", "vcf", 1035, 150, "DNA"), ("f_bam", "bam", 560, 250, "QC"),
    ("f_fq_rna", "fastq", 40, 330, "RNA"), ("f_counts", "tsv", 900, 330, "RNA"),
    ("f_idat", "idat", 40, 460, "METH"), ("f_beta", "tsv", 900, 460, "METH"),
    ("f_fasta", "fasta", 40, 40, "REF"),
]
# tracks: line, from, to (station or file ids)
TRACKS = [
    ("DNA", "f_fq_dna", "dqc"), ("DNA", "dqc", "dtrim"), ("DNA", "dtrim", "dalign"), ("DNA", "dalign", "dmd"),
    ("DNA", "dmd", "dbqsr"), ("DNA", "dbqsr", "dgerm"), ("DNA", "dbqsr", "dsom"), ("DNA", "dgerm", "dann"),
    ("DNA", "dsom", "dann"), ("DNA", "dann", "f_vcf"),
    ("RNA", "f_fq_rna", "rqc"), ("RNA", "rqc", "rtrim"), ("RNA", "rtrim", "ralign"), ("RNA", "ralign", "rcount"),
    ("RNA", "rcount", "rtpm"), ("RNA", "rtpm", "f_counts"),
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


class Track(QGraphicsItem):
    def __init__(self, line, a, b):
        super().__init__()
        self.line, self.a, self.b = line, a, b
        self.colour = QColor(LINES[line][0])
        self.active = True
        self.train = None                     # 0..1 progress of the animated train, None = idle
        self.setZValue(-1)
        self.path = QPainterPath()
        self.refresh()

    def refresh(self):
        self.prepareGeometryChange()
        a, b = self.a.anchor(out=True), self.b.anchor(out=False)
        if self.line == "REF":                     # reference line: drop vertically into the aligner
            mid = QPointF(b.x(), a.y())
            p = metro_path(a, mid); p.lineTo(b)
            self.path = p
        else:
            self.path = metro_path(a, b)
        self.update()

    def boundingRect(self):
        return self.path.boundingRect().adjusted(-14, -14, 14, 14)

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
        base = QColor(self.colour)
        if not self.active:
            base = QColor("#e3dccd")
        elif st == PENDING:
            base.setAlpha(70)
        width = 9 if self.line not in ("QC",) else 6
        pen = QPen(base, width, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin)
        if self.line == "REF":
            pen.setStyle(Qt.SolidLine)
        p.setPen(pen); p.setBrush(Qt.NoBrush); p.drawPath(self.path)
        if st == RUNNING and self.train is not None and self.active:
            # lit portion behind the train + glowing train
            n = 40
            lit = QPainterPath(self.path.pointAtPercent(0))
            for i in range(1, n + 1):
                lit.lineTo(self.path.pointAtPercent(min(1.0, self.train * i / n)))
            p.setPen(QPen(QColor(self.colour), width, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin)); p.drawPath(lit)
            pt = self.path.pointAtPercent(self.train)
            g = QRadialGradient(pt, 16)
            g.setColorAt(0, QColor(255, 240, 180, 255)); g.setColorAt(0.35, QColor(242, 182, 50, 220)); g.setColorAt(1, QColor(242, 182, 50, 0))
            p.setPen(Qt.NoPen); p.setBrush(g); p.drawEllipse(pt, 16, 16)
            p.setBrush(QColor("white")); p.drawEllipse(pt, 3.5, 3.5)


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
        self.setCursor(Qt.ClosedHandCursor); super().mousePressEvent(e)

    def mouseReleaseEvent(self, e):
        self.setCursor(Qt.OpenHandCursor); super().mouseReleaseEvent(e)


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
        return QRectF(-70, -48, 140, 96)

    def set_state(self, st):
        self.state = st
        for t in self.tracks:
            t.update()
        self.update()

    def paint(self, p, option, widget=None):
        p.setRenderHint(QPainter.Antialiasing)
        dim = not self.active
        if self.state == RUNNING:
            for k, base in ((0, 1.0), (1, 0.5)):
                ph = (self.pulse / (2 * math.pi) + k * 0.5) % 1.0
                rr = R + 4 + ph * 18
                c = QColor(ST_COL[RUNNING]); c.setAlpha(int(170 * (1 - ph) * base))
                p.setPen(QPen(c, 3)); p.setBrush(Qt.NoBrush); p.drawEllipse(QPointF(0, 0), rr, rr)
        if self.state in (DONE, FAILED, RUNNING):
            glow = QRadialGradient(QPointF(0, 0), R + 12)
            c = QColor(ST_COL[self.state]); c.setAlpha(110); glow.setColorAt(0.5, c); c.setAlpha(0); glow.setColorAt(1, c)
            p.setPen(Qt.NoPen); p.setBrush(glow); p.drawEllipse(QPointF(0, 0), R + 12, R + 12)
        fill = ST_COL.get(self.state, QColor("white"))
        p.setPen(QPen(QColor("#c9c0ad") if dim else INK, 3)); p.setBrush(fill if not dim else QColor("#f4efe4"))
        p.drawEllipse(QPointF(0, 0), R, R)
        p.setPen(QPen(QColor("white"), 2.4, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
        if self.state == DONE:
            p.drawPolyline([QPointF(-5, 0), QPointF(-1.5, 4), QPointF(5.5, -4)])
        elif self.state == FAILED:
            p.drawLine(QPointF(-4.5, -4.5), QPointF(4.5, 4.5)); p.drawLine(QPointF(4.5, -4.5), QPointF(-4.5, 4.5))
        elif self.state == RUNNING:
            p.setPen(Qt.NoPen); p.setBrush(QColor("white")); p.drawEllipse(QPointF(0, 0), 3.5, 3.5)
        f = QFont("Segoe UI"); f.setPointSizeF(9); f.setBold(True); p.setFont(f)
        p.setPen(QColor("#b9b09d") if dim else QColor("#1b1f2a"))
        rect = QRectF(-70, -46, 140, 26) if self.where == "above" else QRectF(-70, 20, 140, 26)
        p.drawText(rect, Qt.AlignHCenter | (Qt.AlignBottom if self.where == "above" else Qt.AlignTop), self.label)


class FileBadge(Node):
    def __init__(self, fid, label, line):
        super().__init__()
        self.fid, self.label, self.line = fid, label, line
        self.active = True
        self.setZValue(3)

    W, H = 62, 74

    def anchor(self, out=True):
        return self.pos() + QPointF(self.W / 2 if out else -self.W / 2, 0)

    def boundingRect(self):
        return QRectF(-self.W / 2 - 6, -self.H / 2 - 4, self.W + 12, self.H + 8)

    def paint(self, p, option, widget=None):
        p.setRenderHint(QPainter.Antialiasing)
        w, h, fold = self.W, self.H, 16
        x0, y0 = -w / 2 + 6, -h / 2
        page = QPainterPath(QPointF(x0, y0))
        page.lineTo(x0 + w - 12 - fold, y0); page.lineTo(x0 + w - 12, y0 + fold)
        page.lineTo(x0 + w - 12, y0 + h); page.lineTo(x0, y0 + h); page.closeSubpath()
        dim = not self.active
        p.setPen(QPen(QColor("#cfc6b3") if dim else INK, 2)); p.setBrush(QColor("white")); p.drawPath(page)
        corner = QPainterPath(QPointF(x0 + w - 12 - fold, y0))
        corner.lineTo(x0 + w - 12 - fold, y0 + fold); corner.lineTo(x0 + w - 12, y0 + fold); corner.closeSubpath()
        p.setBrush(QColor("#cfc6b3") if dim else INK); p.drawPath(corner)
        band = QRectF(-w / 2, -11, w, 24)
        p.setPen(Qt.NoPen); p.setBrush(QColor("#d9d1bf") if dim else QColor("#111111"))
        p.drawRoundedRect(band, 6, 6)
        f = QFont("Segoe UI"); f.setPointSizeF(11); f.setBold(True); p.setFont(f)
        p.setPen(QColor("white")); p.drawText(band, Qt.AlignCenter, self.label)


class PipelineGraph(QGraphicsView):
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
        p.fillRect(rect, QColor("#fcfaf5"))
        p.setPen(QPen(QColor("#ebe4d4"), 1.4))
        step = 24
        x0, y0 = int(rect.left()) - int(rect.left()) % step, int(rect.top()) - int(rect.top()) % step
        p.drawPoints([QPointF(x, y) for x in range(x0, int(rect.right()) + step, step)
                      for y in range(y0, int(rect.bottom()) + step, step)])

    # ---------------- state ----------------
    def reset(self, lanes: set[str], sample_lane: dict[str, str]):
        lanes = lanes or {"DNA", "RNA", "METH"}
        self.sample_lane = sample_lane; self.current = []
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
        if task.startswith(("mutect2_", "varscan2_", "consensus_", "annotate_", "haplotypecaller_",
                            "germline_filter_", "bqsr_", "markdup_", "bwa_", "sort_")):
            return "DNA"
        if task.startswith(("hisat2_", "rnasort_", "counts_", "rna_matrices")):
            return "RNA"
        if task.startswith("methylation_"):
            return "METH"
        for s, ln in sorted(self.sample_lane.items(), key=lambda kv: -len(kv[0])):
            if task.endswith("_" + s):
                return ln
        return None

    def _stations(self):
        return {k: v for k, v in self.items_.items() if isinstance(v, Station)}

    def task_started(self, task: str, already_done=False):
        st = self._stations()
        for sid in self.current:
            if st[sid].state == RUNNING:
                st[sid].set_state(DONE)
        lane = self._lane_of(task)
        hits = [sid for sid, s in st.items() if (lane is None or s.line == lane) and task.startswith(self.prefix[sid])]
        for sid in hits:
            if st[sid].state != FAILED:
                st[sid].set_state(DONE if already_done else RUNNING)
        self.current = [] if already_done else hits
        for t in self.tracks:
            t.train = 0.0 if (isinstance(t.b, Station) and t.b.sid in self.current and t.line != "REF") else None
            t.update()

    def finished(self, ok: bool):
        st = self._stations()
        for sid in self.current:
            st[sid].set_state(DONE if ok else FAILED)
        self.current = []
        for t in self.tracks:
            t.train = None; t.update()

    def _tick(self):
        st = self._stations()
        for sid in self.current:
            st[sid].pulse = (st[sid].pulse + 0.11) % (2 * math.pi); st[sid].update()
        for t in self.tracks:
            if t.train is not None:
                t.train = (t.train + 0.018) % 1.0; t.update()

