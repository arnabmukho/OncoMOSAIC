"""Custom-painted widgets: omics stat tiles and the live pipeline map."""
from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt, QTimer  # noqa: F401
from PySide6.QtGui import QColor, QFont, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import QSizePolicy, QWidget

PENDING, RUNNING, DONE, FAILED, SKIPPED = "pending", "running", "done", "failed", "skipped"
STATE_COL = {PENDING: "#d9d1bf", RUNNING: "#f2b632", DONE: "#2f9e62", FAILED: "#d64541", SKIPPED: "#2f9e62"}


def tint(hex_colour: str, amount: float) -> QColor:
    """Blend a colour towards white (amount 0 = colour, 1 = white)."""
    c = QColor(hex_colour)
    return QColor(int(c.red() + (255 - c.red()) * amount), int(c.green() + (255 - c.green()) * amount),
                  int(c.blue() + (255 - c.blue()) * amount))


class StatTile(QWidget):
    """Soft tinted tile: monogram badge, large count, caption."""

    def __init__(self, monogram: str, caption: str, colour: str):
        super().__init__()
        self.mono, self.caption, self.colour, self.value = monogram, caption, colour, 0
        self.setMinimumHeight(92)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.phase = (hash(caption) % 100) / 100.0
        _subscribe(self)

    def setValue(self, v: int):
        self.value = v
        self.update()

    def paintEvent(self, _):
        p = QPainter(self); p.setRenderHint(QPainter.Antialiasing)
        r = QRectF(self.rect()).adjusted(1, 1, -1, -1)
        p.setPen(QPen(tint(self.colour, 0.72), 1))
        p.setBrush(tint(self.colour, 0.9))
        p.drawRoundedRect(r, 16, 16)
        # decorative arc in the corner (a quarter "mosaic" ring)
        p.save(); p.setClipRect(r.adjusted(r.width() * 0.62, 0, 0, 0))
        p.setPen(Qt.NoPen); p.setBrush(tint(self.colour, 0.84))
        p.drawEllipse(QPointF(r.right() - 8, r.top() + 8), 44, 44)
        p.setBrush(tint(self.colour, 0.9)); p.drawEllipse(QPointF(r.right() - 8, r.top() + 8), 30, 30)
        p.restore()
        # travelling light sheen across the tile
        from PySide6.QtGui import QLinearGradient as _LG
        t = (_CLOCK["t"] * 0.22 + self.phase) % 1.6 - 0.3
        sx = r.left() + r.width() * t
        sheen = _LG(QPointF(sx - 60, r.top()), QPointF(sx + 60, r.bottom()))
        sheen.setColorAt(0, QColor(255, 255, 255, 0)); sheen.setColorAt(0.5, QColor(255, 255, 255, 120))
        sheen.setColorAt(1, QColor(255, 255, 255, 0))
        p.setPen(Qt.NoPen); p.setBrush(sheen); p.drawRoundedRect(r, 16, 16)
        glow = QColor(self.colour); glow.setAlpha(int(90 + 60 * math.sin(_CLOCK["t"] * 1.5 + self.phase * 6)))
        p.setPen(QPen(glow, 1.6)); p.setBrush(Qt.NoBrush); p.drawRoundedRect(r, 16, 16)
        # badge
        d = 46
        badge = QRectF(r.left() + 18, r.center().y() - d / 2, d, d)
        p.setPen(Qt.NoPen); p.setBrush(QColor(self.colour)); p.drawEllipse(badge)
        f = QFont(self.font()); f.setBold(True); f.setPointSizeF(10.5 if len(self.mono) > 2 else 12)
        p.setFont(f); p.setPen(QColor("white")); p.drawText(badge, Qt.AlignCenter, self.mono)
        # value + caption
        x = badge.right() + 16
        f = QFont("Georgia"); f.setPointSize(22); p.setFont(f); p.setPen(tint(self.colour, -0.0).darker(135))
        p.drawText(QRectF(x, r.top() + 10, r.width() - x, 42), Qt.AlignLeft | Qt.AlignVCenter, str(self.value))
        f = QFont(self.font()); f.setPointSizeF(9); p.setFont(f); p.setPen(QColor("#6f685b"))
        p.drawText(QRectF(x, r.top() + 50, r.width() - x, 26), Qt.AlignLeft | Qt.AlignVCenter, self.caption)


# lane -> list of (node_id, label, task-name prefixes); "fork" groups are drawn stacked
LANES = [
    ("DNA", "Genome", "#3a9bdc", [
        ("dqc", "FastQC", ("fastqc_",)), ("dtrim", "Trimming", ("fastp_",)), ("dalign", "BWA-MEM", ("bwa_", "sort_")),
        ("dmd", "Duplicates", ("markdup_",)), ("dbqsr", "BQSR", ("bqsr_",)),
        (("dgerm", "Germline", ("haplotypecaller_", "germline_filter_")),
         ("dsom", "Somatic", ("mutect2_", "varscan2_", "consensus_"))),
        ("dann", "Annotation", ("annotate_",))]),
    ("RNA", "Transcriptome", "#8f63e8", [
        ("rqc", "FastQC", ("fastqc_",)), ("rtrim", "Trimming", ("fastp_",)), ("ralign", "HISAT2", ("hisat2_", "rnasort_")),
        ("rcount", "featureCounts", ("counts_",)), ("rtpm", "TPM · FPKM", ("rna_matrices",))]),
    ("METH", "Epigenome", "#e0a526", [
        ("mread", "IDAT import", ("methylation_",)), ("mqc", "Detection P", ("methylation_",)),
        ("mnorm", "Normalisation", ("methylation_",)), ("mbeta", "β · M values", ("methylation_",))]),
]


class PipelineMap(QWidget):
    """Lane diagram of the analysis; nodes light up as the engine reports progress."""

    def __init__(self):
        super().__init__()
        self.state: dict[str, str] = {}
        self.active_lanes = {"DNA", "RNA", "METH"}
        self.sample_lane: dict[str, str] = {}        # sample name -> lane
        self.current: list[str] = []
        self.phase = 0.0
        self.timer = QTimer(self); self.timer.timeout.connect(self._tick); self.timer.start(60)
        self.setMinimumHeight(120 * 3 + 30)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)

    # ---------------- state ----------------
    def reset(self, lanes: set[str], sample_lane: dict[str, str]):
        self.active_lanes, self.sample_lane = lanes or {"DNA", "RNA", "METH"}, sample_lane
        self.state.clear(); self.current = []
        self.update()

    def _nodes_for(self, task: str) -> list[str]:
        lane = None
        for s, ln in sorted(self.sample_lane.items(), key=lambda kv: -len(kv[0])):
            if task.endswith(s) or f"_{s}_" in task or task.endswith(f"_{s}"):
                lane = ln; break
        if task.startswith(("mutect2_", "varscan2_", "consensus_", "annotate_")):
            lane = "DNA"
        if task.startswith(("rna_matrices",)):
            lane = "RNA"
        if task.startswith("methylation_"):
            lane = "METH"
        out = []
        for ln, _, _, nodes in LANES:
            if lane and ln != lane:
                continue
            for n in nodes:
                for nid, _, pre in (n if isinstance(n[0], tuple) else (n,)):
                    if task.startswith(pre):
                        out.append(nid)
        return out

    def task_started(self, task: str, already_done: bool = False):
        for nid in self.current:
            if self.state.get(nid) == RUNNING:
                self.state[nid] = DONE
        nodes = self._nodes_for(task)
        for nid in nodes:
            if self.state.get(nid) != FAILED:
                self.state[nid] = DONE if already_done else RUNNING
        self.current = [] if already_done else nodes
        self.update()

    def finished(self, ok: bool):
        for nid in self.current:
            self.state[nid] = DONE if ok else FAILED
        self.current = []
        self.update()

    def _tick(self):
        if self.current:
            self.phase = (self.phase + 0.12) % (2 * math.pi)
            self.update()

    # ---------------- painting ----------------
    def paintEvent(self, _):
        p = QPainter(self); p.setRenderHint(QPainter.Antialiasing)
        W = self.width()
        lane_h, top = 120, 6
        label_w = 128
        for li, (lane, title, colour, nodes) in enumerate(LANES):
            y0 = top + li * lane_h
            active = lane in self.active_lanes
            band = QRectF(0, y0, W - 1, lane_h - 12)
            p.setPen(Qt.NoPen); p.setBrush(tint(colour, 0.93 if active else 0.97)); p.drawRoundedRect(band, 14, 14)
            # lane label
            p.setBrush(QColor(colour) if active else tint(colour, 0.6))
            p.drawRoundedRect(QRectF(0, y0, 6, lane_h - 12), 3, 3)
            f = QFont("Georgia"); f.setPointSize(12); p.setFont(f); p.setPen(QColor("#1d2d50" if active else "#a49b88"))
            p.drawText(QRectF(18, y0 + 12, label_w, 24), Qt.AlignLeft, title)
            f = QFont(self.font()); f.setPointSizeF(8); p.setFont(f); p.setPen(QColor("#8a8272"))
            p.drawText(QRectF(18, y0 + 36, label_w, 18), Qt.AlignLeft, {"DNA": "WES · WGS · panel", "RNA": "total RNA-seq",
                                                                      "METH": "450K · EPIC · EPICv2"}[lane])
            # nodes
            n = len(nodes)
            x_start, x_end = label_w + 20, W - 20
            step = (x_end - x_start) / n
            nw, nh = min(118, step - 22), 34
            cy = y0 + (lane_h - 12) / 2
            prev_right = []
            for i, node in enumerate(nodes):
                cx = x_start + step * i + step / 2
                group = node if isinstance(node[0], tuple) else (node,)
                ys = [cy] if len(group) == 1 else [cy - 22, cy + 22]
                rects = []
                for (nid, text, _), y in zip(group, ys):
                    rects.append((nid, text, QRectF(cx - nw / 2, y - nh / 2, nw, nh)))
                # connectors from previous nodes
                for pr in prev_right:
                    for _, _, rc in rects:
                        self._connector(p, pr, QPointF(rc.left(), rc.center().y()), active)
                for nid, text, rc in rects:
                    self._node(p, rc, text, self.state.get(nid, PENDING), colour, active)
                prev_right = [QPointF(rc.right(), rc.center().y()) for _, _, rc in rects]

    def _connector(self, p, a: QPointF, b: QPointF, active):
        path = QPainterPath(a)
        mx = (a.x() + b.x()) / 2
        path.cubicTo(QPointF(mx, a.y()), QPointF(mx, b.y()), b)
        p.setPen(QPen(QColor("#b9ae96" if active else "#ddd5c4"), 2)); p.setBrush(Qt.NoBrush)
        p.drawPath(path)
        p.setBrush(QColor("#b9ae96" if active else "#ddd5c4")); p.setPen(Qt.NoPen)
        p.drawPolygon([b, QPointF(b.x() - 7, b.y() - 4), QPointF(b.x() - 7, b.y() + 4)])

    def _node(self, p, r: QRectF, text, state, lane_colour, active):
        col = QColor(STATE_COL[state])
        if state == RUNNING:                         # pulsing halo
            a = int(70 + 60 * (1 + math.sin(self.phase)) / 2)
            halo = QColor(col); halo.setAlpha(a)
            p.setPen(Qt.NoPen); p.setBrush(halo)
            p.drawRoundedRect(r.adjusted(-6, -6, 6, 6), 14, 14)
        if state == PENDING:
            p.setPen(QPen(tint(lane_colour, 0.45) if active else QColor("#e4ddcf"), 1.5))
            p.setBrush(QColor("#fffdf8"))
        else:
            p.setPen(Qt.NoPen); p.setBrush(col)
        p.drawRoundedRect(r, 10, 10)
        # status glyph
        glyph = {DONE: "✓", SKIPPED: "✓", FAILED: "✕", RUNNING: "●", PENDING: ""}[state]
        f = QFont(self.font()); f.setPointSizeF(8.8); f.setBold(state != PENDING); p.setFont(f)
        p.setPen(QColor("white") if state != PENDING else QColor("#5d574b" if active else "#b5ad9c"))
        label = f"{glyph}  {text}" if glyph else text
        p.drawText(r, Qt.AlignCenter, label)


class Legend(QWidget):
    """Metro lines + station states."""

    def __init__(self):
        super().__init__(); self.setFixedHeight(46); self.setMinimumWidth(760)

    def paintEvent(self, _):
        from .gui_graph import LINES
        p = QPainter(self); p.setRenderHint(QPainter.Antialiasing)
        f = QFont(self.font()); f.setPointSizeF(8.5); p.setFont(f)
        x = 0
        for lid in ("DNA", "RNA", "METH", "REF", "QC"):
            col, name = LINES[lid]
            p.setPen(QPen(QColor(col), 6, Qt.SolidLine, Qt.RoundCap)); p.drawLine(QPointF(x + 3, 11), QPointF(x + 25, 11))
            p.setPen(QColor("#4b463c")); short = name.split(":")[0]
            p.drawText(QRectF(x + 32, 0, 150, 22), Qt.AlignVCenter, short)
            x += 40 + p.fontMetrics().horizontalAdvance(short) + 18
        x = 0
        for st, name, col in ((PENDING, "waiting", "#ffffff"), (RUNNING, "running", STATE_COL[RUNNING]),
                              (DONE, "completed", STATE_COL[DONE]), (FAILED, "failed", STATE_COL[FAILED])):
            p.setPen(QPen(QColor("#14213d"), 2)); p.setBrush(QColor(col)); p.drawEllipse(QPointF(x + 8, 34), 6, 6)
            p.setPen(QColor("#4b463c")); p.drawText(QRectF(x + 20, 24, 90, 22), Qt.AlignVCenter, name)
            x += 100


# ---------------------------------------------------------------- animated chrome
from PySide6.QtGui import QConicalGradient, QLinearGradient, QRadialGradient  # noqa: E402
from PySide6.QtWidgets import QFrame  # noqa: E402

_CLOCK = {"t": 0.0, "subs": []}


def _clock_tick():
    _CLOCK["t"] += 0.04
    for w in list(_CLOCK["subs"]):
        try:
            if w.isVisible():
                w.update()
        except RuntimeError:          # widget deleted
            _CLOCK["subs"].remove(w)


def _subscribe(w):
    if "timer" not in _CLOCK:
        _CLOCK["timer"] = QTimer(); _CLOCK["timer"].timeout.connect(_clock_tick); _CLOCK["timer"].start(40)
    _CLOCK["subs"].append(w)


class AuroraSidebar(QFrame):
    """Deep aubergine-to-teal gradient with slowly drifting omics-coloured light."""

    BLOBS = [("#3a9bdc", 0.25, 0.18, 0.9), ("#8f63e8", 0.75, 0.48, 1.3), ("#e0a526", 0.3, 0.82, 0.7),
             ("#2a9d8f", 0.8, 0.95, 1.1)]

    def __init__(self):
        super().__init__(); self.setObjectName("sidebar"); _subscribe(self)

    def paintEvent(self, _):
        p = QPainter(self); p.setRenderHint(QPainter.Antialiasing)
        w, h = self.width(), self.height()
        g = QLinearGradient(0, 0, w * 0.4, h)
        g.setColorAt(0, QColor("#24123a")); g.setColorAt(0.55, QColor("#16233f")); g.setColorAt(1, QColor("#0c3a40"))
        p.fillRect(self.rect(), g)
        t = _CLOCK["t"]
        for col, fx, fy, speed in self.BLOBS:
            cx = w * (fx + 0.18 * math.sin(t * 0.35 * speed + fy * 6))
            cy = h * (fy + 0.05 * math.cos(t * 0.3 * speed + fx * 5))
            r = w * 0.95
            rg = QRadialGradient(QPointF(cx, cy), r)
            c = QColor(col); c.setAlpha(70); rg.setColorAt(0, c); c.setAlpha(0); rg.setColorAt(1, c)
            p.setPen(Qt.NoPen); p.setBrush(rg); p.drawEllipse(QPointF(cx, cy), r, r)
        # fine sheen on the right edge
        edge = QLinearGradient(w - 1, 0, w - 1, h)
        edge.setColorAt(0, QColor(255, 255, 255, 0)); edge.setColorAt(0.5, QColor(255, 255, 255, 50)); edge.setColorAt(1, QColor(255, 255, 255, 0))
        p.setPen(QPen(edge, 1)); p.drawLine(w - 1, 0, w - 1, h)


class GlowCard(QFrame):
    """Rounded card with a glowing border in the layer colour and a light band sweeping around it."""

    def __init__(self, colour: str = "#14213d"):
        super().__init__()
        self.colour = QColor(colour); self.offset = (hash(colour) % 360)
        self.setObjectName("glowcard"); self.setAttribute(Qt.WA_StyledBackground, False)
        _subscribe(self)

    def paintEvent(self, _):
        p = QPainter(self); p.setRenderHint(QPainter.Antialiasing)
        r = QRectF(self.rect()).adjusted(6, 6, -6, -6)
        c = self.colour
        # outer soft halo
        for i, a in enumerate((18, 10, 5)):
            halo = QColor(c); halo.setAlpha(a)
            p.setPen(QPen(halo, 2)); p.setBrush(Qt.NoBrush)
            p.drawRoundedRect(r.adjusted(-2 - i * 2, -2 - i * 2, 2 + i * 2, 2 + i * 2), 18 + i * 2, 18 + i * 2)
        # body: warm paper with a whisper of the layer colour at the top
        body = QLinearGradient(r.topLeft(), r.bottomLeft())
        body.setColorAt(0, tint(c.name(), 0.93)); body.setColorAt(0.35, QColor("#fffdf8")); body.setColorAt(1, QColor("#fffdf8"))
        p.setPen(Qt.NoPen); p.setBrush(body); p.drawRoundedRect(r, 16, 16)
        # rotating illuminated border
        ang = (self.offset + _CLOCK["t"] * 40) % 360
        cg = QConicalGradient(r.center(), -ang)
        base = tint(c.name(), 0.55)
        bright = QColor(c); bright.setAlpha(255)
        cg.setColorAt(0.0, bright); cg.setColorAt(0.08, base); cg.setColorAt(0.5, tint(c.name(), 0.7))
        cg.setColorAt(0.92, base); cg.setColorAt(1.0, bright)
        p.setPen(QPen(cg, 2.2)); p.setBrush(Qt.NoBrush); p.drawRoundedRect(r, 16, 16)
        # moving highlight dot riding the border
        path = QPainterPath(); path.addRoundedRect(r, 16, 16)
        pt = path.pointAtPercent(((ang / 360.0) + 0.0) % 1.0)
        rg = QRadialGradient(pt, 14)
        hc = QColor(c); hc.setAlpha(150); rg.setColorAt(0, QColor(255, 255, 255, 220)); rg.setColorAt(0.3, hc)
        hc.setAlpha(0); rg.setColorAt(1, hc)
        p.setPen(Qt.NoPen); p.setBrush(rg); p.drawEllipse(pt, 14, 14)
