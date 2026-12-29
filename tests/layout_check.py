"""Finds what is badly drawn in a matplotlib figure or in a Qt window, at the size that it has."""
import json
import math
import os
import re
import sys
from itertools import combinations

LOWEST = 90  # px at 100 dpi. Measured 2026-12-28: the squashed graph had 65, the lowest one accepted by the user 128
TOUCH = 1.5  # px that two boxes may share


# ---------------------------------------------------------------- shapes
def _corners(x0, y0, x1, y1, angle=0.0, size=None):
    """Corners of a box; for an inclined text, of the inclined box with the same centre."""
    if size is None or angle % 90 == 0:
        return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    cx, cy, (w, h), a = (x0 + x1) / 2, (y0 + y1) / 2, size, math.radians(angle)
    return [(cx + sx * w / 2 * math.cos(a) - sy * h / 2 * math.sin(a), cy + sx * w / 2 * math.sin(a) + sy * h / 2 * math.cos(a))
            for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]


def _depth(a, b):
    """How much two convex shapes share, in px (0 or less: they do not touch)."""
    least = math.inf
    for shape in (a, b):
        for (x0, y0), (x1, y1) in zip(shape, shape[1:] + shape[:1]):
            length = math.hypot(x1 - x0, y1 - y0)
            if length < 1e-9:
                continue
            nx, ny = (y1 - y0) / length, (x0 - x1) / length
            pa, pb = [x * nx + y * ny for x, y in a], [x * nx + y * ny for x, y in b]
            least = min(least, min(max(pa), max(pb)) - max(min(pa), min(pb)))
    return least


# ---------------------------------------------------------------- figures of matplotlib
def _texts(figure, renderer):
    """[(what it is, text, corners)] of the texts that are drawn."""
    from matplotlib.text import Annotation

    found = []

    def add(kind, t, inside=None):
        text = t.get_text().strip()
        if not text or not t.get_visible() or not t.get_alpha() in (None,) and t.get_alpha() == 0:
            return
        box = t.get_window_extent(renderer)
        if inside is not None and t.get_clip_on() and not inside.overlaps(box):
            return
        if isinstance(t, Annotation) and not t._check_xy(renderer):
            return
        size = None
        if t.get_rotation() % 90:
            lines = [renderer.get_text_width_height_descent(x, t.get_fontproperties(), False)[:2] for x in text.split("\n")]
            size = max(w for w, _ in lines), sum(h for _, h in lines) * (1.2 if len(lines) > 1 else 1)
        found.append((kind, text.replace("\n", " / "), _corners(box.x0, box.y0, box.x1, box.y1, t.get_rotation(), size)))

    for t in figure.texts:
        add("text of the figure", t)
    if getattr(figure, "_suptitle", None) is not None and figure._suptitle not in figure.texts:
        add("title of the figure", figure._suptitle)
    for ax in figure.axes:
        if not ax.get_visible():
            continue
        for t in (ax.title, ax._left_title, ax._right_title):
            add("title", t)
        if ax.axison:
            for axis in (ax.xaxis, ax.yaxis):
                if not axis.get_visible():
                    continue
                add("label of the axis", axis.label)
                add("scale of the axis", axis.get_offset_text())
                for tick in axis._update_ticks():
                    for t in (tick.label1, tick.label2):
                        add("number or name of the axis", t)
        for t in ax.texts:
            add("text on the graph", t, ax.bbox)
        for legend in _legends(ax):
            for t in legend.get_texts():
                add("legend", t)
    return found


def _legends(ax):
    from matplotlib.legend import Legend

    return [x for x in ax.get_children() if isinstance(x, Legend) and x.get_visible()]


def figure_problems(figure, name="figure", lowest=LOWEST, allow=()):
    """List of what is badly drawn. allow: kinds of problem that this figure may have ('touch', 'cut', 'legend', 'low')."""
    import numpy as np

    figure.canvas.draw()
    renderer = figure.canvas.get_renderer() if hasattr(figure.canvas, "get_renderer") else figure._get_renderer()
    problems, scale = [], figure.dpi / 100
    texts = _texts(figure, renderer)
    width, height = figure.bbox.width, figure.bbox.height
    if "touch" not in allow:
        for (ka, a, ca), (kb, b, cb) in combinations(texts, 2):
            if _depth(ca, cb) > TOUCH * scale:
                problems.append(f"{name}: two texts touch: {ka} '{a[:60]}' and {kb} '{b[:60]}'")
    if "cut" not in allow:
        for kind, text, corners in texts:
            if min(x for x, _ in corners) < -TOUCH * scale or max(x for x, _ in corners) > width + TOUCH * scale \
                    or min(y for _, y in corners) < -TOUCH * scale or max(y for _, y in corners) > height + TOUCH * scale:
                problems.append(f"{name}: text out of the figure: {kind} '{text[:60]}'")
    for ax in figure.axes:
        if not ax.get_visible():
            continue
        box = ax.get_window_extent(renderer)
        bar = getattr(ax, "_colorbar", None) is not None
        if "low" not in allow and not bar and min(box.height, box.width) < lowest * scale:
            problems.append(f"{name}: squashed graph '{ax.get_title()[:60]}': {box.width / scale:.0f} x {box.height / scale:.0f} px "
                            f"(at least {lowest})")
        if "touch" not in allow:
            for points in ax.collections:
                if not hasattr(points, "get_sizes") or not points.get_visible() or not len(points.get_sizes()):
                    continue
                centres, sizes = points.get_offset_transform().transform(points.get_offsets()), points.get_sizes()
                for k, (x, y) in enumerate(np.ma.filled(centres, np.nan)):
                    radius = math.sqrt(sizes[k % len(sizes)]) / 2 * figure.dpi / 72
                    if radius < 4 * scale or not math.isfinite(x + y):
                        continue
                    for kind, text, corners in texts:
                        if kind == "text on the graph" and _depth(corners, _corners(x - radius, y - radius, x + radius, y + radius)) > 2 * scale:
                            problems.append(f"{name}: the text '{text[:60]}' is on a point of the graph")
        if "legend" in allow:
            continue
        for legend in _legends(ax):
            place = legend.get_window_extent(renderer)
            for other in figure.axes:
                for line in other.lines:
                    if not line.get_visible() or line.get_transform() != other.transData or len(line.get_xdata()) < 2:
                        continue
                    points = other.transData.transform(np.column_stack([np.asarray(line.get_xdata(orig=False), float),
                                                                         np.asarray(line.get_ydata(orig=False), float)]))
                    points = points[np.isfinite(points).all(axis=1)]
                    if len(points) < 2:
                        continue
                    steps = np.linspace(0, 1, 25)[:, None, None]
                    path = (points[:-1] + (points[1:] - points[:-1]) * steps).reshape(-1, 2)
                    on = (path > (place.x0 + 2, place.y0 + 2)).all(axis=1) & (path < (place.x1 - 2, place.y1 - 2)).all(axis=1)
                    view = other.bbox
                    on &= (path[:, 0] >= view.x0) & (path[:, 0] <= view.x1) & (path[:, 1] >= view.y0) & (path[:, 1] <= view.y1)
                    if on.any():
                        problems.append(f"{name}: the legend covers the data of '{str(line.get_label())[:40]}' in '{ax.get_title()[:40]}'")
    return _note("figure", name, list(dict.fromkeys(problems)))


# ---------------------------------------------------------------- windows of Qt
def _qt():
    for binding in ("PySide6", "PyQt6", "PySide2", "PyQt5"):
        if binding in sys.modules or f"{binding}.QtWidgets" in sys.modules:
            return __import__(f"{binding}.QtWidgets", fromlist=["x"]), __import__(f"{binding}.QtCore", fromlist=["x"])
    raise RuntimeError("no Qt program is running here")


def window_problems(window, name=None, lowest=LOWEST, allow=()):
    """The same for a window that is shown: its controls and the figures inside it.
    A control with the property "floating" (a notice that is on the window for some seconds) is not judged."""
    W, C = _qt()
    name = name or window.windowTitle() or type(window).__name__
    for _ in range(3):
        W.QApplication.processEvents()
    problems, placed = [], []

    def label(w):
        text = next((getattr(w, f)() for f in ("text", "title") if callable(getattr(w, f, None))), "")
        text = re.sub(r"<[^>]+>|&(?=\w)", "", str(text))
        return f"{type(w).__name__} {w.objectName()} '{text[:50]}'".replace("  ", " ")

    content = (W.QLabel, W.QAbstractButton, W.QLineEdit, W.QAbstractItemView, W.QPlainTextEdit, W.QTextEdit, W.QComboBox)
    kinds = [*content, W.QGroupBox]  # not findChildren(QWidget): the closed dialogs would stay in memory
    if "matplotlib.backends.backend_qt" in sys.modules:
        kinds.append(sys.modules["matplotlib.backends.backend_qt"].FigureCanvasQT)
    for w in [w for kind in kinds for w in window.findChildren(kind)]:
        if not w.isVisible() or w.window() is not window.window() or w.visibleRegion().isEmpty():
            continue
        up = w
        while up is not None and up is not window and not up.property("floating"):
            up = up.parentWidget()
        if up is not None and up is not window:
            continue
        if hasattr(w, "figure") and hasattr(w, "draw_idle"):
            bar = getattr(w, "toolbar", None)
            zoomed = bar is not None and getattr(bar, "_nav_stack", None) is not None and bar._nav_stack() is not None
            if w.figure.axes and not zoomed:  # the person chose that part of the graph
                problems += figure_problems(w.figure, f"{name}, graph {w.objectName()}".rstrip(), lowest, allow)
        cut = False
        if isinstance(w, W.QLabel):
            text = w.text()
            if w.sizePolicy().horizontalPolicy() == W.QSizePolicy.Policy.Ignored:
                pass  # it shortens its text by itself
            elif text and (w.pixmap() is None or w.pixmap().isNull()):
                if w.wordWrap():
                    cut = w.heightForWidth(w.width()) > w.height() + 2
                else:
                    cut = w.sizeHint().width() > w.width() + 2 or w.sizeHint().height() > w.height() + 3
        elif isinstance(w, (W.QPushButton, W.QCheckBox, W.QRadioButton)) and w.text():
            hint = w.sizeHint()
            cut = hint.width() > w.width() + 2 or hint.height() > w.height() + 3
        elif isinstance(w, W.QGroupBox) and w.title():
            cut = w.fontMetrics().horizontalAdvance(w.title()) > w.width()
        elif isinstance(w, W.QComboBox) and w.currentText():
            cut = w.fontMetrics().horizontalAdvance(w.currentText()) > w.width() - 16
        elif isinstance(w, W.QTableView) and w.model() is not None and w.horizontalHeader().isVisible():
            header = w.horizontalHeader()
            for k in range(w.model().columnCount()):
                if not w.isColumnHidden(k) and "cut" not in allow:
                    if header.sectionSizeHint(k) > header.sectionSize(k) + 2 or w.sizeHintForColumn(k) > w.columnWidth(k) + 2:
                        problems.append(f"{name}: column {k + 1} of the table {w.objectName()} is cut")
        elif isinstance(w, W.QListWidget) and w.count():
            if w.sizeHintForColumn(0) > w.viewport().width() + 2 and not w.horizontalScrollBar().isVisible() and not w.wordWrap():
                cut = True
        if cut and "cut" not in allow:
            problems.append(f"{name}: text cut: {label(w)}, {w.width()} x {w.height()} px, needs {w.sizeHint().width()} x {w.sizeHint().height()}")
        if isinstance(w, content) or hasattr(w, "draw_idle"):
            if isinstance(w, W.QLabel) and not w.text() and (w.pixmap() is None or w.pixmap().isNull()):
                continue
            seen, up = C.QRect(w.mapTo(window, C.QPoint(0, 0)), w.size()), w.parentWidget()
            while up is not None and up is not window:  # the part inside the panels that hold it; without its shadow
                seen, up = seen.intersected(C.QRect(up.mapTo(window, C.QPoint(0, 0)), up.size())), up.parentWidget()
            placed.append((w, seen))
    if "over" not in allow:
        for (a, ra), (b, rb) in combinations(placed, 2):
            shared = ra.intersected(rb)
            if shared.width() > 2 and shared.height() > 2 and not a.isAncestorOf(b) and not b.isAncestorOf(a):
                problems.append(f"{name}: one control on another: {label(a)} and {label(b)}")
    return _note("window", name, list(dict.fromkeys(problems)))


def _note(kind, name, problems):
    if os.environ.get("LAYOUT_LOG"):
        with open(os.environ["LAYOUT_LOG"], "a", encoding="utf-8") as f:
            f.write(json.dumps([kind, name, problems]) + "\n")
    return problems
