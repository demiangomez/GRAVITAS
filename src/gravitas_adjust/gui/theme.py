"""Look of the program, defined once for all the windows: colours, fonts, borders and shadows.

Light theme with the scarlet and the greys of The Ohio State University (bux.osu.edu/color/primary-colors): scarlet for
the banner, the icons and the buttons, white and greys for the rest, and no tints of scarlet. As scarlet is not a warning
here, errors and alarms are orange. The colours of the relief and the figure of the LOOCV are not part of the theme.
"""

from __future__ import annotations

import ctypes
import sys
from importlib.resources import as_file, files

from PySide6.QtCore import QByteArray, QRectF, QSize, Qt
from PySide6.QtGui import QColor, QFont, QFontDatabase, QIcon, QPainter, QPalette, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import QFrame, QGraphicsDropShadowEffect, QHBoxLayout, QLabel, QSizePolicy, QVBoxLayout, QWidget

SCARLET, SCARLET_DARK, SCARLET_DARKEST = "#BA0C2F", "#70071C", "#4A0513"
GREY, GREY_LIGHT, GREY_DARK = "#BFC6CB", "#DFE3E5", "#4A4F53"
SUCCESS, ERROR = "#0F7B0F", "#C2410C"
ALARM, ALARM_BORDER, CAUTION = "#FFF7ED", "#EA580C", "#FEF3C7"
BACKGROUND, HOVER, CARD = "#F6F7F8", "#EFF1F2", "#FFFFFF"
TEXT, SECONDARY, TERTIARY, DISABLED = "#212325", "#646A6E", "#868E92", "#A1A1A1"
BORDER, BORDER_LIGHT = "#DFE3E5", "#EFF1F2"
GOOD = "#ECFDF5"  # soft background of what can be used

# marks on maps and lists
LARGE, LARGE_LINE = "#FEE2E2", "#DC2626"  # large residuals, "in red" in the windows
OFF, NEGATIVE = "#3B82F6", "#1D4ED8"  # switched off; negative residual, the opposite of scarlet
SELECTED = "#0891B2"  # station or line selected on a map

# one colour for each quantity, in every graph
GRAVITY, RESIDUAL, LIMIT = GREY_DARK, SCARLET, SCARLET_DARK
UNCERTAINTY, FREE_AIR, BOUGUER, ABSOLUTE = TERTIARY, SCARLET, SCARLET_DARK, SCARLET
SERIES = (SCARLET, GREY_DARK, NEGATIVE, "#CA8A04", "#0D9488", TERTIARY, SCARLET_DARK)

UI_FONTS = ("Segoe UI Variable Text", "Segoe UI", "Helvetica Neue", "Noto Sans", "Liberation Sans", "DejaVu Sans", "Arial")
NUMBER_FONTS = ("Cascadia Code", "Consolas", "Menlo", "Liberation Mono", "DejaVu Sans Mono", "Courier New")


def installed(families) -> list[str]:
    """The families that this computer has (Qt is slow, and complains, when it looks for one that is missing)."""
    known = set(QFontDatabase.families())
    return [name for name in families if name in known] or [QFontDatabase.systemFont(QFontDatabase.GeneralFont).family()]


def number_font(points, bold=False) -> QFont:
    font = QFont(installed(NUMBER_FONTS))
    font.setStyleHint(QFont.StyleHint.Monospace)
    font.setPointSizeF(points)
    font.setBold(bold)
    return font


def ui_font(points, weight=QFont.Weight.DemiBold) -> QFont:
    font = QFont(installed(UI_FONTS))
    font.setPointSizeF(points)
    font.setWeight(weight)
    return font


# drawn for GRAVITAS on a grid of 24 x 24
ICONS = {
    "folder": '<path d="M3 7.5a2 2 0 0 1 2-2h4l2 2.3h8a2 2 0 0 1 2 2V17a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2z"/>',
    "gravimeter": '<path d="M7 9h10v10a1.5 1.5 0 0 1-1.5 1.5h-7A1.5 1.5 0 0 1 7 19z"/><path d="M9.500 9V6h5v3M12 6V3.500"/>'
                  '<circle cx="12" cy="14.500" r="2.800"/><path d="M12 14.500l1.500-1.500"/>',
    "line": '<circle cx="4.500" cy="17.500" r="2"/><circle cx="10" cy="8" r="2"/><circle cx="15" cy="14.500" r="2"/>'
            '<circle cx="20" cy="5.500" r="2"/><path d="M5.500 15.800L9 9.700M11.300 9.600l2.400 3.300"/>'
            '<path d="M16 12.800l3.100-5.600"/>',
    "station": '<path d="M12 21s-6.500-6-6.500-11a6.500 6.500 0 0 1 13 0c0 5-6.500 11-6.500 11z"/>'
               '<circle cx="12" cy="10" r="2.300"/>',
    "coordinates": '<circle cx="12" cy="12" r="6"/><path d="M12 3v5M12 16v5M3 12h5M16 12h5"/>',
    "absolute": '<path d="M12 4l8 15H4z"/><path d="M12 9.500v5M10 12.800l2 2 2-2"/>',
    "adjust": '<circle cx="12" cy="5" r="2"/><circle cx="5" cy="18" r="2"/><circle cx="19" cy="18" r="2"/>'
              '<path d="M11 6.800L6 16.200M13 6.800l5 9.400M7 18h10"/>',
    "statistics": '<path d="M4 4v16h16"/><path d="M8 16v-4M12 16V8M16 16v-6"/>',
    "bell": '<path d="M6 17V11a6 6 0 0 1 12 0v6l1.500 1.500h-15z"/><path d="M10 21h4M12 5V3.500"/>',
    "compare": '<path d="M4 8h14M15 5l3 3-3 3M20 16H6M9 13l-3 3 3 3"/>',
}


class Drawing(QWidget):
    """One of the drawings of the program. It is painted as lines, not as an image, so it is sharp on every screen."""

    def __init__(self, name, height, meaning):
        super().__init__()
        self.drawing = QSvgRenderer(QByteArray((files("gravitas_adjust") / "data" / name).read_bytes()), self)
        shape = self.drawing.viewBoxF()
        self.setFixedSize(round(height * shape.width() / shape.height()), height)
        self.setAccessibleName(meaning)

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.drawing.render(painter, QRectF(self.rect()))


class PathLabel(QLabel):
    """Path of a folder: a long one is shortened in the middle, so it does not widen the window."""

    def __init__(self, text=""):
        super().__init__(text)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)

    def paintEvent(self, event):
        shown = self.fontMetrics().elidedText(self.text(), Qt.TextElideMode.ElideMiddle, self.width())
        QPainter(self).drawText(self.rect(), Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, shown)


def svg_pixmap(content: bytes, size, opacity=1.0, scale=2) -> QPixmap:
    """Image of a drawing with `scale` pixels per point."""
    pixmap = QPixmap(scale * size, scale * size)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    painter.setOpacity(opacity)
    QSvgRenderer(QByteArray(content)).render(painter, QRectF(0, 0, scale * size, scale * size))
    painter.end()
    pixmap.setDevicePixelRatio(scale)
    return pixmap


def icon(name, size=40, colour=SCARLET) -> QIcon:
    drawing = (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" fill="none" stroke="{colour}" stroke-width="1.6" '
        f'stroke-linecap="round" stroke-linejoin="round">{ICONS[name]}</svg>'
    ).encode()
    made = QIcon()
    for scale in (1, 2, 3):  # pixels per point of the screen
        made.addPixmap(svg_pixmap(drawing, size, scale=scale))
        made.addPixmap(svg_pixmap(drawing, size, 0.4, scale), QIcon.Mode.Disabled)
    return made


def logo(size) -> QPixmap:
    """The G of GRAVITAS: its bar turns down into the arrow of gravity, and the ring joins the stations of a network.

    Up to 32 points it is drawn without the stations, which would not be seen.
    """
    name = "logo.svg" if size > 32 else "logo_small.svg"
    return svg_pixmap((files("gravitas_adjust") / "data" / name).read_bytes(), size)


def program_icon() -> QIcon:
    made = QIcon()
    for size in (8, 12, 16, 24, 32, 64, 128, 256):
        pixmap = logo(size)
        pixmap.setDevicePixelRatio(1)
        made.addPixmap(pixmap)
    return made


def shadow(widget) -> None:
    effect = QGraphicsDropShadowEffect(widget)
    effect.setBlurRadius(12)
    effect.setOffset(0, 3)
    effect.setColor(QColor(0, 0, 0, 15))
    widget.setGraphicsEffect(effect)


def make_primary(button) -> None:
    """Main action, in full colour, for a button that a message window has already drawn."""
    button.setProperty("kind", "primary")
    button.style().unpolish(button)
    button.style().polish(button)


def section(text) -> QLabel:
    """Title of a part of a window."""
    label = QLabel(text)
    label.setProperty("role", "section")
    return label


class NumberCard(QFrame):
    """A quantity: name (unit), value in large digits, and a scarlet band on top. Flat: only the texts, inside a panel."""

    def __init__(self, name, unit="", flat=False):
        super().__init__()
        self.setProperty("role", "flat" if flat else "card")
        self.title, self.value = QLabel(name.upper() + (f" ({unit})" if unit else "")), QLabel("–")
        self.title.setProperty("role", "caption")
        self.value.setFont(number_font(20, bold=True))
        layout = QVBoxLayout(self)
        layout.setSpacing(2)
        if flat:
            layout.setContentsMargins(0, 0, 0, 0)
        else:
            layout.setContentsMargins(12, 0, 12, 8)
            band = QFrame()
            band.setFixedHeight(3)
            band.setStyleSheet(f"background-color: {SCARLET}; border: none; border-radius: 1px;")
            layout.addWidget(band)
            layout.addSpacing(6)
        for label in (self.title, self.value):
            label.setAlignment(Qt.AlignmentFlag.AlignCenter)
            layout.addWidget(label)
        self.show_value(None)

    def show_value(self, text, alarm=False):
        self.value.setText("–" if text is None else str(text))
        self.value.setStyleSheet(f"color: {TERTIARY if text is None else ERROR if alarm else TEXT};")
        self.setProperty("alarm", bool(alarm))
        self.style().unpolish(self)
        self.style().polish(self)


def palette() -> QPalette:
    made = QPalette()
    role = QPalette.ColorRole
    for name, colour in (
        (role.Window, BACKGROUND), (role.WindowText, TEXT), (role.Base, CARD), (role.AlternateBase, BACKGROUND),
        (role.Text, TEXT), (role.Button, CARD), (role.ButtonText, TEXT), (role.Highlight, GREY_LIGHT),
        (role.HighlightedText, TEXT), (role.ToolTipBase, CARD), (role.ToolTipText, TEXT), (role.Link, SCARLET),
        (role.PlaceholderText, TERTIARY),
    ):
        made.setColor(name, QColor(colour))
    for name in (role.WindowText, role.Text, role.ButtonText):
        made.setColor(QPalette.ColorGroup.Disabled, name, QColor(DISABLED))
    return made


def style_sheet(icons) -> str:
    return f"""
QMainWindow, QDialog {{ background-color: {BACKGROUND}; }}
QToolTip {{ background-color: {CARD}; color: {TEXT}; border: 1px solid {BORDER}; padding: 4px; }}
QLabel[role="section"], QGroupBox {{ font-weight: 600; }}
QLabel[role="secondary"] {{ color: {SECONDARY}; }}
QLabel[role="brand"] {{ color: {SCARLET}; }}
QLabel[role="chip"] {{ color: {CARD}; background-color: {SCARLET_DARK}; border-radius: 11px; padding: 3px 12px;
    font-weight: 600; }}
QLabel[role="alarm"] {{ color: {ERROR}; background-color: {ALARM}; border: 1px solid {ALARM_BORDER}; border-radius: 8px;
    padding: 4px; font-weight: 600; }}
QFrame[role="banner"] {{ background-color: {SCARLET}; border: none; }}
QFrame[role="banner"] QLabel[role="subtitle"] {{ color: {CARD}; }}
QLabel[role="caption"] {{ color: {SECONDARY}; font-weight: 600; }}
QFrame[role="line"] {{ background-color: {BORDER}; border: none; }}
QFrame[role="header"] {{ background-color: {CARD}; border: none; border-bottom: 1px solid {BORDER}; }}
QFrame[role="card"] {{ background-color: {CARD}; border: 1px solid {BORDER_LIGHT}; border-radius: 12px; }}
QFrame[role="card"][alarm="true"] {{ background-color: {ALARM}; border: 1px solid {ALARM_BORDER}; }}
QFrame[role="card"] QLabel, QFrame[role="header"] QLabel {{ border: none; }}

QGroupBox {{ background-color: {CARD}; border: 1px solid {BORDER_LIGHT}; border-radius: 12px; margin-top: 24px;
    padding: 6px; }}
QGroupBox::title {{ subcontrol-origin: margin; subcontrol-position: top left; left: 2px; top: 2px; color: {TEXT}; }}

QPushButton {{ background-color: {CARD}; color: {SCARLET}; border: 1px solid {BORDER}; border-radius: 8px;
    padding: 6px 12px; min-height: 20px; font-weight: 600; }}
QPushButton:hover {{ background-color: {HOVER}; border-color: {GREY}; }}
QPushButton:pressed {{ background-color: {GREY_LIGHT}; border-color: {SCARLET}; }}
QPushButton:focus {{ border-color: {SCARLET}; }}
QPushButton:disabled {{ color: {DISABLED}; background-color: {HOVER}; border-color: {BORDER_LIGHT}; }}
QPushButton[kind="primary"] {{ background-color: {SCARLET}; color: {CARD}; border: 1px solid {SCARLET}; }}
QPushButton[kind="primary"]:hover {{ background-color: {SCARLET_DARK}; border-color: {SCARLET_DARK}; }}
QPushButton[kind="primary"]:pressed, QPushButton[kind="primary"]:focus {{ border-color: {SCARLET_DARKEST}; }}
QPushButton[kind="primary"]:pressed {{ background-color: {SCARLET_DARKEST}; }}
QPushButton[kind="primary"]:disabled {{ background-color: {BORDER}; color: {SECONDARY}; border-color: {BORDER}; }}

QToolButton[role="bell"] {{ background-color: transparent; color: {CARD}; border: 1px solid transparent;
    border-radius: 8px; padding: 5px; font-weight: 600; }}
QToolButton[role="bell"]:hover {{ background-color: {SCARLET_DARK}; }}
QToolButton[role="bell"]:focus {{ border-color: {CARD}; }}
QFrame[role="toast"] {{ background-color: {CARD}; border: 1px solid {GREY}; border-left: 5px solid {SUCCESS};
    border-radius: 8px; }}
QFrame[role="toast"][careful="true"] {{ border-left-color: {ALARM_BORDER}; }}
QFrame[role="toast"] QLabel {{ border: none; background-color: transparent; }}

QToolButton[role="task"] {{ background-color: {CARD}; color: {GREY_DARK}; font-size: 17px; border: 1px solid {BORDER_LIGHT};
    border-radius: 16px; padding: 12px 2px; font-weight: 600; }}
QToolButton[role="task"]:hover {{ background-color: {HOVER}; border-color: {GREY}; }}
QToolButton[role="task"]:focus {{ border: 2px solid {SCARLET}; }}
QToolButton[role="task"]:pressed {{ background-color: {GREY_LIGHT}; border: 2px solid {SCARLET}; }}
QToolButton[role="task"]:disabled {{ color: {DISABLED}; }}

QLineEdit, QPlainTextEdit, QComboBox, QDateTimeEdit {{ background-color: {CARD}; color: {TEXT};
    border: 1px solid {BORDER}; border-radius: 8px; padding: 4px 8px; }}
QLineEdit, QComboBox, QDateTimeEdit {{ min-height: 20px; }}
QLineEdit:focus, QPlainTextEdit:focus, QComboBox:focus, QDateTimeEdit:focus {{ border-color: {SCARLET}; }}
QLineEdit:read-only {{ background-color: {HOVER}; }}
QAbstractItemView QLineEdit {{ border-radius: 0; padding: 0 2px; min-height: 0; }}
QComboBox::drop-down, QDateTimeEdit::drop-down {{ border: none; width: 26px; }}
QComboBox::down-arrow, QDateTimeEdit::down-arrow {{ image: url("{icons}/chevron_down.svg"); width: 12px; height: 12px; }}

QListWidget, QTableWidget {{ background-color: {CARD}; border: 1px solid {BORDER}; border-radius: 8px; padding: 2px;
    gridline-color: {BORDER_LIGHT}; outline: none; }}
QListWidget::item:hover {{ background-color: {HOVER}; }}
QListWidget::item:selected, QTableWidget::item:selected {{ background-color: {GREY_LIGHT}; }}
QHeaderView, QTableCornerButton::section {{ background-color: {HOVER}; border: none; }}
QHeaderView::section {{ background-color: {HOVER}; color: {SECONDARY}; border: none; border-bottom: 1px solid {BORDER};
    padding: 5px 3px; font-weight: 600; }}

QCheckBox, QRadioButton {{ spacing: 7px; }}
QCheckBox::indicator, QRadioButton::indicator, QTableWidget::indicator {{ width: 15px; height: 15px;
    background-color: {CARD}; border: 1px solid {TERTIARY}; }}
QCheckBox::indicator, QTableWidget::indicator {{ border-radius: 4px; }}
QRadioButton::indicator {{ border-radius: 8px; }}
QCheckBox::indicator:hover, QRadioButton::indicator:hover {{ border-color: {SCARLET}; }}
QCheckBox::indicator:checked, QTableWidget::indicator:checked {{ background-color: {SCARLET}; border-color: {SCARLET};
    image: url("{icons}/check.svg"); }}
QRadioButton::indicator:checked {{ background-color: {SCARLET}; border-color: {SCARLET}; image: url("{icons}/dot.svg"); }}

QMenuBar {{ background-color: {CARD}; border-bottom: 1px solid {BORDER}; padding: 3px; }}
QMenuBar::item {{ padding: 5px 11px; border-radius: 8px; background-color: transparent; }}
QMenuBar::item:selected {{ background-color: {GREY_LIGHT}; color: {SCARLET_DARK}; }}
QMenuBar::item:disabled {{ color: {DISABLED}; }}
QMenu {{ background-color: {CARD}; border: 1px solid {BORDER}; padding: 5px; }}
QMenu::item {{ padding: 6px 22px; border-radius: 6px; }}
QMenu::item:selected {{ background-color: {GREY_LIGHT}; color: {SCARLET_DARK}; }}
QMenu::item:disabled {{ color: {DISABLED}; }}

QToolBar {{ background-color: {CARD}; border: none; spacing: 2px; padding: 2px; }}
QToolBar[plain="true"] {{ background-color: {BACKGROUND}; }}
QToolBar QToolButton {{ border: none; border-radius: 8px; padding: 4px; }}
QToolBar QToolButton:hover {{ background-color: {HOVER}; }}
QToolBar QToolButton:checked, QToolBar QToolButton:pressed {{ background-color: {GREY_LIGHT}; }}
QStatusBar {{ background-color: {CARD}; color: {SECONDARY}; border-top: 1px solid {BORDER}; }}
QSplitter::handle {{ background-color: transparent; }}
QProgressBar {{ background-color: {HOVER}; border: none; border-radius: 6px; min-height: 12px; text-align: center; }}
QProgressBar::chunk {{ background-color: {SCARLET}; border-radius: 6px; }}
QScrollBar:vertical {{ background-color: transparent; width: 11px; margin: 1px; }}
QScrollBar:horizontal {{ background-color: transparent; height: 11px; margin: 1px; }}
QScrollBar::handle {{ background-color: {TERTIARY}; border-radius: 4px; min-height: 28px; min-width: 28px; }}
QScrollBar::handle:hover {{ background-color: {SECONDARY}; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QScrollBar::add-page, QScrollBar::sub-page {{ background-color: transparent; }}
"""


GRAPHS = {
    "axes.edgecolor": BORDER, "axes.labelcolor": SECONDARY, "xtick.color": SECONDARY, "ytick.color": SECONDARY,
    "text.color": TEXT, "axes.titlecolor": TEXT, "figure.facecolor": CARD, "axes.facecolor": CARD,
    "legend.edgecolor": BORDER, "axes.axisbelow": True, "axes.titleweight": "normal",
}


def apply(application) -> None:
    """Theme of the whole program, also on a computer set to dark windows."""
    import matplotlib
    from cycler import cycler

    application.setStyle("Fusion")
    application.styleHints().setColorScheme(Qt.ColorScheme.Light)
    application.setPalette(palette())
    application.setWindowIcon(program_icon())
    if sys.platform == "win32":  # otherwise the taskbar shows the icon of Python
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("gravitas-adjust")
    points = max(application.font().pointSizeF(), 10)
    application.setFont(ui_font(points, QFont.Weight.Normal))
    with as_file(files("gravitas_adjust") / "data" / "icons") as folder:
        application.setStyleSheet(style_sheet(folder.as_posix()))
    matplotlib.rcParams.update(GRAPHS | {"axes.prop_cycle": cycler(color=SERIES)})


def graph_toolbar(canvas, parent):
    """Buttons to zoom, move and save a graph."""
    from matplotlib.backends.backend_qtagg import NavigationToolbar2QT

    class Toolbar(NavigationToolbar2QT):
        # without Subplots, which does nothing here (the margins of the graphs are computed by themselves), and without
        # Customize, which accepts scales that the values cannot have and leaves a graph that fails each time it is drawn
        toolitems = [item for item in NavigationToolbar2QT.toolitems if item[0] not in ("Subplots", "Customize")]

        def save_figure(self, *args):
            from .common import waiting

            with waiting():  # for the name of the file
                return super().save_figure(*args)

    made = Toolbar(canvas, parent)
    made.setIconSize(QSize(20, 20))
    return made


def thin_line(horizontal) -> QFrame:
    """Separates the parts of a panel."""
    line = QFrame()
    line.setProperty("role", "line")
    line.setFixedHeight(1) if horizontal else line.setFixedWidth(1)
    return line


def number_row(cards) -> QWidget:
    row = QWidget()
    layout = QHBoxLayout(row)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(14)
    for card in cards:
        layout.addWidget(card, 1)
    return row
