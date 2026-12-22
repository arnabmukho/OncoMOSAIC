"""Light / dark / system themes.

The interface is designed in one (light, paper-and-ink) palette. Dark mode maps each light
surface and text colour to a dark counterpart; omics-layer, state and sidebar colours stay the
same in both themes. Every painted colour goes through C() and the style sheet through qss(), so a
theme switch is a palette swap plus a repaint.
"""
from __future__ import annotations

import re

from PySide6.QtCore import QSettings, Qt
from PySide6.QtWidgets import QWidget
from PySide6.QtGui import QColor, QGuiApplication, QPalette

MODES = ("system", "light", "dark")

DARK = {
    # surfaces
    "#f6f1e7": "#14161b", "#fffdf8": "#1d2027", "#fcfaf5": "#181b21", "#fbf7ee": "#1a1d23",
    "#ffffff": "#23262e", "#f4efe4": "#22262d", "#f1eadb": "#252930", "#efe8d9": "#2a2e36",
    "#ebe3d2": "#2a2e36", "#ebe4d4": "#2a2e36", "#f3e3d4": "#3b2c26", "#f3fbf6": "#1b2a22",
    "#fff3ec": "#2b201c", "#e9b9a8": "#6b3a2c",
    # lines and borders
    "#e3dccb": "#30353f", "#e3dccd": "#3a404b", "#e8e0cf": "#3a404b", "#e4ddcf": "#3a404b",
    "#ddd5c4": "#3d434e", "#d5ccb6": "#3d434e", "#d9d0bc": "#3d434e", "#d7dde6": "#3a404b",
    "#d9d1bf": "#4a505b", "#d6cdbb": "#4a505b", "#d8d2c4": "#4a505b", "#cfc6b3": "#4a505b",
    "#cbbf9f": "#4d5462", "#d3c9b3": "#454b57", "#c9c0ad": "#545b67",
    # muted and body text
    "#b9b09d": "#6b7280", "#b5ad9c": "#6b7280", "#b9ae96": "#7a8190", "#a49b88": "#8a909c",
    "#8a8272": "#9a958b", "#8a93a3": "#9aa3b3", "#7a7468": "#a39e94", "#6f685b": "#aaa49a",
    "#5d574b": "#c4bfb3", "#4b463c": "#cfcabe", "#22252b": "#e8e4da", "#1b1f2a": "#eef0f4",
    "#14213d": "#e6ebf5", "#1d2d50": "#c9d6f0",
}

_state = {"dark": False, "mode": "system"}
_HEX = re.compile(r"#[0-9a-fA-F]{6}\b")


def is_dark() -> bool:
    return _state["dark"]


def hexmap(h: str) -> str:
    return DARK.get(h.lower(), h) if _state["dark"] else h


def C(*args) -> QColor:
    """Themed QColor: a '#rrggbb' string is mapped to its dark counterpart in dark mode."""
    if len(args) == 1 and isinstance(args[0], str):
        return QColor(hexmap(args[0]))
    return QColor(*args)


def base_rgb() -> tuple[int, int, int]:
    """What 'tint towards white' blends into: white in light mode, the card colour in dark mode."""
    c = QColor(hexmap("#ffffff"))
    return c.red(), c.green(), c.blue()


def qss(text: str) -> str:
    return _HEX.sub(lambda m: hexmap(m.group(0)), text) if _state["dark"] else text


def saved_mode() -> str:
    m = QSettings("OncoMOSAIC", "OncoMOSAIC").value("theme", "system")
    return m if m in MODES else "system"


def save_mode(mode: str) -> None:
    QSettings("OncoMOSAIC", "OncoMOSAIC").setValue("theme", mode)


def system_is_dark() -> bool:
    try:
        return QGuiApplication.styleHints().colorScheme() == Qt.ColorScheme.Dark
    except Exception:  # Qt < 6.5 or offscreen platform
        return False


def palette() -> QPalette:
    p = QPalette()
    roles = {
        QPalette.Window: "#f6f1e7", QPalette.Base: "#ffffff", QPalette.AlternateBase: "#fbf7ee",
        QPalette.Button: "#fffdf8", QPalette.ToolTipBase: "#fffdf8", QPalette.ToolTipText: "#22252b",
        QPalette.WindowText: "#22252b", QPalette.Text: "#22252b", QPalette.ButtonText: "#22252b",
        QPalette.PlaceholderText: "#7a7468", QPalette.BrightText: "#ffffff",
        QPalette.Highlight: "#e4572e", QPalette.HighlightedText: "#ffffff", QPalette.Link: "#3a9bdc",
    }
    for role, col in roles.items():
        keep = role in (QPalette.Highlight, QPalette.HighlightedText, QPalette.Link, QPalette.BrightText)
        p.setColor(role, QColor(col if keep else hexmap(col)))
    for role in (QPalette.WindowText, QPalette.Text, QPalette.ButtonText):
        p.setColor(QPalette.Disabled, role, QColor(hexmap("#b5ad9c")))
    return p


def resolve(mode: str) -> bool:
    return system_is_dark() if mode == "system" else mode == "dark"


def apply(app, mode: str, stylesheet: str) -> None:
    """Apply a theme to the whole application and repaint every widget and graphics scene."""
    _state["mode"] = mode
    _state["dark"] = resolve(mode)
    app.setPalette(palette())
    app.setStyleSheet(qss(stylesheet))
    for w in app.allWidgets():
        sc = getattr(w, "scene", None)
        if callable(sc) and sc() is not None:
            sc().update()
        # QWidget.update explicitly: item views overload update(index) and reject a bare call
        QWidget.update(w)
