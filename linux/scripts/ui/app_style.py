"""
Common UI style, so that the Linux version looks like the Windows version.

- Windows: only the window icon is set (ISSM_FORCE_FUSION=1 applies the Linux style).
- Linux/macOS: Qt "Fusion" style, a fixed light palette, and the bundled Selawik font
  in place of Segoe UI (nearly the same width, so text fits the fixed layout).
"""
import os
import sys

from PySide6.QtGui import QColor, QFont, QFontDatabase, QIcon, QPalette
from PySide6.QtWidgets import QApplication

IS_WINDOWS = os.name == "nt"
WINDOWS_UI_FONT = "Segoe UI"
FONT_FALLBACKS = ["Selawik", "Noto Sans", "DejaVu Sans", "Liberation Sans"]

_applied = False


def _ui_dir_candidates():
    here = os.path.dirname(os.path.abspath(__file__))
    dirs = [here]
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        dirs.append(os.path.join(meipass, "ui"))
    return dirs


def _find_ui_file(*parts):
    for base in _ui_dir_candidates():
        path = os.path.join(base, *parts)
        if os.path.exists(path):
            return path
    return None


def load_bundled_fonts():
    fonts_dir = _find_ui_file("fonts")
    loaded = []
    if not fonts_dir:
        return loaded
    for name in sorted(os.listdir(fonts_dir)):
        if name.lower().endswith((".ttf", ".otf")):
            font_id = QFontDatabase.addApplicationFont(os.path.join(fonts_dir, name))
            if font_id != -1:
                loaded.extend(QFontDatabase.applicationFontFamilies(font_id))
    return loaded


def windows_light_palette():
    p = QPalette()
    window = QColor("#F0F0F0")
    text = QColor("#000000")
    disabled_text = QColor("#787878")
    roles = {
        QPalette.Window: window,
        QPalette.WindowText: text,
        QPalette.Base: QColor("#FFFFFF"),
        QPalette.AlternateBase: QColor("#F7F7F7"),
        QPalette.ToolTipBase: QColor("#FFFFDC"),
        QPalette.ToolTipText: text,
        QPalette.PlaceholderText: QColor("#6D6D6D"),
        QPalette.Text: text,
        QPalette.Button: window,
        QPalette.ButtonText: text,
        QPalette.BrightText: QColor("#FFFFFF"),
        QPalette.Light: QColor("#FFFFFF"),
        QPalette.Midlight: QColor("#E3E3E3"),
        QPalette.Mid: QColor("#A0A0A0"),
        QPalette.Dark: QColor("#A0A0A0"),
        QPalette.Shadow: QColor("#696969"),
        QPalette.Highlight: QColor("#0078D7"),
        QPalette.HighlightedText: QColor("#FFFFFF"),
        QPalette.Link: QColor("#0066CC"),
        QPalette.LinkVisited: QColor("#800080"),
    }
    for role, color in roles.items():
        p.setColor(QPalette.All, role, color)
    for role in (QPalette.WindowText, QPalette.Text, QPalette.ButtonText):
        p.setColor(QPalette.Disabled, role, disabled_text)
    p.setColor(QPalette.Disabled, QPalette.Highlight, QColor("#C0C0C0"))
    return p


def get_app_icon():
    path = _find_ui_file("icons", "in_silico_icon.png")
    return QIcon(path) if path else QIcon()


def apply_app_style(app=None):
    """Call right after creating QApplication; repeated calls have no effect."""
    global _applied
    app = app or QApplication.instance()
    if app is None or _applied:
        return
    _applied = True

    icon = get_app_icon()
    if not icon.isNull():
        app.setWindowIcon(icon)

    if IS_WINDOWS and not os.environ.get("ISSM_FORCE_FUSION"):
        return

    app.setStyle("Fusion")
    app.setPalette(windows_light_palette())

    load_bundled_fonts()
    QFont.insertSubstitutions(WINDOWS_UI_FONT, FONT_FALLBACKS)
    font = QFont(WINDOWS_UI_FONT, 9)
    font.setStyleHint(QFont.SansSerif)
    app.setFont(font)
