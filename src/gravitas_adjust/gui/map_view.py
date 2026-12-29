"""Map of the network: Mercator projection, relief, coast, borders, stations and lines (MATLAB CssVisualization)."""

from __future__ import annotations

import math
import os
import threading
from importlib.resources import files

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtWidgets import QVBoxLayout, QWidget

from ..io.topography import CLASS_COLOURS, CLASS_LIMITS, shaded_image, topography
from . import theme
from .common import dialogs

NORMAL = NODE = theme.TEXT
SELECTED, WRONG, SWITCHED_OFF = theme.SELECTED, theme.LARGE_LINE, theme.OFF
POSITIVE, NEGATIVE = theme.SCARLET, theme.NEGATIVE
NO_RELIEF = (
    "The map is drawn without relief, because no elevation data could be read for this area: GRAVITAS could not download "
    "them from NOAA (no internet connection?) and there is no saved copy for this area on this computer. GRAVITAS "
    "tries again every minute while the window is open; the relief is downloaded once and then kept on this computer."
)
RELIEF_AGAIN = 60_000  # ms
_STEPS = (0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 5, 10, 20, 30, 60)


def project(lat, lon):
    """Mercator coordinates (radians) of latitudes and longitudes in degrees."""
    lat = np.clip(np.asarray(lat, dtype=float), -85, 85)
    return np.radians(np.asarray(lon, dtype=float)), np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))


def not_a_strip(lat_limits, lon_limits, most=2.5):
    """The same limits, with the short side made longer if needed: a network along a road, or a station with a wrong
    coordinate, gives a map that can be read."""
    (south, north), (west, east) = lat_limits, lon_limits
    cosine = max(math.cos(math.radians((south + north) / 2)), 0.05)
    width, height = (east - west) * cosine, north - south
    if width > most * height:
        more = (width / most - height) / 2
        south, north = max(south - more, min(south, -85)), min(north + more, max(north, 85))
    elif height > most * width:
        more = (height / most - width) / 2 / cosine
        west, east = west - more, east + more
    return (south, north), (west, east)


def most_ticks(shape):
    """How many steps of longitude and of latitude have room in a map with this width / height."""
    return max(1, min(5, round(6 * shape))), max(1, min(6, round(15 / shape)))


def degree_ticks(limits, kind, most=5):
    """Round degree values inside the limits and their labels, for example 83.5°W."""
    span = limits[1] - limits[0]
    step = next((s for s in _STEPS if span / s <= most), _STEPS[-1])
    first, last = math.ceil(limits[0] / step - 1e-9), math.floor(limits[1] / step + 1e-9)
    decimals = 0 if step >= 1 else 2 if step in (0.05, 0.25) else 1
    ticks, labels = [], []
    for k in range(first, last + 1):
        value = k * step
        if abs(value) < 1e-9:
            letter = ""
        elif kind == "lon":
            letter = "E" if value > 0 else "W"
        else:
            letter = "N" if value > 0 else "S"
        ticks.append(value)
        labels.append(f"{abs(value):.{decimals}f}°{letter}")
    return ticks, labels


def map_lines():
    """Coast and borders of Natural Earth (public domain, 1:50 million)."""
    with files("gravitas_adjust.data").joinpath("map_lines.npz").open("rb") as stream, np.load(stream) as saved:
        return saved["coast"], saved["borders"]


class MapView(QWidget):
    """Map with its toolbar (zoom, pan, save figure)."""

    relief_ready = Signal(object)

    no_relief_told = False  # the message is shown once, not in every window

    def __init__(self, stations, lines=(), parent=None):
        super().__init__(parent)
        self.stations, self.lines = list(stations), list(lines)
        self.relief_source = None
        self.figure = Figure(layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setObjectName("axMap")
        self.canvas.setMinimumSize(360, 260)  # a narrow window never squeezes the map away
        self.toolbar = theme.graph_toolbar(self.canvas, self)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.toolbar)
        layout.addWidget(self.canvas, 1)
        self._pick = None
        self._paths = []
        self._line_art = self._line_marks = self._station_art = self._ag_art = None
        self._residual_art = []
        self.canvas.mpl_connect("button_press_event", self._clicked)
        self._draw_base()
        self.relief_ready.connect(self._draw_relief)
        self._load_relief()

    # --------------------------------------------------------------- base map
    def _draw_base(self):
        if self.stations:
            lat, lon = [s.lat for s in self.stations], [s.lon for s in self.stations]
            self.lat_limits, self.lon_limits = (min(lat) - 0.1, max(lat) + 0.1), (min(lon) - 0.1, max(lon) + 0.1)
            self.lat_limits, self.lon_limits = not_a_strip(self.lat_limits, self.lon_limits)
        else:  # an empty project shows the world until the first stations exist
            self.lat_limits, self.lon_limits = (-70, 80), (-180, 180)
        self.ax = self.figure.add_subplot()
        self.ax.set_facecolor(theme.HOVER)
        self.ax.set_aspect("equal", adjustable="box")
        margin = max(self.lat_limits[1] - self.lat_limits[0], self.lon_limits[1] - self.lon_limits[0])
        for points in map_lines():
            near = (
                (points[:, 0] > self.lon_limits[0] - margin)
                & (points[:, 0] < self.lon_limits[1] + margin)
                & (points[:, 1] > self.lat_limits[0] - margin)
                & (points[:, 1] < self.lat_limits[1] + margin)
            )
            shown = np.where(near[:, None], points, np.nan)
            keep = near | np.roll(near, 1)
            x, y = project(shown[keep, 1], shown[keep, 0])
            self.ax.plot(x, y, color=theme.SECONDARY, linewidth=0.6, zorder=1)
        x, y = project(self.lat_limits, self.lon_limits)
        self.ax.set_xlim(x)
        self.ax.set_ylim(y)
        self.ax.tick_params(direction="out", labelsize=10)
        self._bar_axes = self.ax.inset_axes((1.015, 0, 0.03, 1))  # inside the axes: the layout leaves room for its numbers
        self._bar = self.figure.colorbar(
            ScalarMappable(Normalize(0, 1), ListedColormap(CLASS_COLOURS)),
            cax=self._bar_axes,
            ticks=np.linspace(0, 1, len(CLASS_LIMITS)),
        )
        self._bar_axes.set_yticklabels([str(v) for v in CLASS_LIMITS])
        self._bar_axes.set_visible(False)
        self.ax.callbacks.connect("xlim_changed", lambda _: self._ticks())
        self.ax.callbacks.connect("ylim_changed", lambda _: self._ticks())
        self._ticks()

    def _ticks(self):
        lon_limits = [min(max(math.degrees(v), -360), 360) for v in self.ax.get_xlim()]
        # far from the Earth (a map made very small with the mouse) the latitude is that of a pole
        lat_limits = [math.degrees(2 * math.atan(math.exp(min(max(v, -20), 20))) - math.pi / 2) for v in self.ax.get_ylim()]
        most_lon, most_lat = most_ticks(max(np.ptp(self.ax.get_xlim()), 1e-9) / max(np.ptp(self.ax.get_ylim()), 1e-9))
        lon, lon_labels = degree_ticks(lon_limits, "lon", most_lon)
        lat, lat_labels = degree_ticks(lat_limits, "lat", most_lat)
        self.ax.set_xticks(project(np.zeros(len(lon)), lon)[0], lon_labels)
        self.ax.set_yticks(project(lat, np.zeros(len(lat)))[1], lat_labels)

    def _load_relief(self):
        limits = self.lon_limits, self.lat_limits

        def work():  # in the background: the first time the elevations come from the internet
            result = topography(*limits)
            try:
                self.relief_ready.emit(result)
            except RuntimeError:
                pass  # the window was closed before the elevations arrived

        threading.Thread(target=work, daemon=True).start()

    def _draw_relief(self, result):
        elevation, lon, lat, source = result
        self.relief_source = source
        if elevation is None:
            if not MapView.no_relief_told and os.environ.get("GRAVITAS_NO_DOWNLOAD") != "1":
                MapView.no_relief_told = True
                dialogs.tell(self, "No relief on the map", NO_RELIEF, careful=True)
            if os.environ.get("GRAVITAS_NO_DOWNLOAD") != "1":  # the internet may be back while the window is open
                QTimer.singleShot(RELIEF_AGAIN, self, self._load_relief)
            return
        image = shaded_image(elevation, lon, lat)
        # rows at equal steps of the projected latitude
        _, y = project(lat, np.zeros(len(lat)))
        rows = np.linspace(y[0], y[-1], len(y))
        nearest = np.round(np.interp(rows, y, np.arange(len(y)))).astype(int)
        half_x, half_y = math.radians(lon[1] - lon[0]) / 2, (rows[1] - rows[0]) / 2
        extent = (math.radians(lon[0]) - half_x, math.radians(lon[-1]) + half_x, rows[0] - half_y, rows[-1] + half_y)
        limits = self.ax.get_xlim(), self.ax.get_ylim()
        self.ax.imshow(image[nearest], extent=extent, origin="lower", interpolation="bilinear", zorder=0)
        self.ax.set_xlim(limits[0])
        self.ax.set_ylim(limits[1])
        self._bar.set_label(f"Elevation (m), {source}")
        self._bar_axes.set_visible(True)
        self.canvas.draw_idle()

    # --------------------------------------------------------------- stations
    def draw_stations(self, is_absolute):
        """Circles, and triangles for the AG stations."""
        for art in (self._station_art, self._ag_art):
            if art is not None:
                art.remove()
        self._station_art = self._ag_art = None
        self._absolute = np.array([bool(is_absolute(s)) for s in self.stations], dtype=bool)
        if self.stations:
            points = np.column_stack(project([s.lat for s in self.stations], [s.lon for s in self.stations]))
            for name, chosen, marker, size, width, order in (
                ("_station_art", ~self._absolute, "o", 16, 1, 4),
                ("_ag_art", self._absolute, "^", 100, 1.2, 6),
            ):
                if chosen.any():
                    art = self.ax.scatter(
                        *points[chosen].T, s=size, marker=marker, facecolor="white", linewidths=width, zorder=order,
                        edgecolors=[NORMAL] * int(chosen.sum()),
                    )
                    setattr(self, name, art)
        self.canvas.draw_idle()

    def select_stations(self, names):
        names = set(names)
        for art, chosen, width in ((self._station_art, ~self._absolute, 1), (self._ag_art, self._absolute, 1.2)):
            if art is None:
                continue
            marked = [s.name in names for s, c in zip(self.stations, chosen) if c]
            art.set_edgecolors([SELECTED if m else NORMAL for m in marked])
            art.set_linewidths([2 if m else width for m in marked])
        self.canvas.draw_idle()

    def draw_nodes(self, node_names, is_absolute):
        """Squares at the nodes of the network and triangles at the AG stations."""
        node_names = set(node_names)
        for marker, size, chosen in (
            ("s", 25, [s for s in self.stations if s.name in node_names and not is_absolute(s)]),
            ("^", 100, [s for s in self.stations if is_absolute(s)]),
        ):
            if chosen:
                x, y = project([s.lat for s in chosen], [s.lon for s in chosen])
                self.ax.scatter(x, y, s=size, marker=marker, facecolor="white", edgecolor=NODE, linewidth=1, zorder=5)
        self.canvas.draw_idle()

    # ------------------------------------------------------------------ lines
    def draw_lines(self, colours, dashed):
        self._paths = [
            np.column_stack(project([s.lat for s in line.stations], [s.lon for s in line.stations]))
            for line in self.lines
        ]
        if not self._paths:
            return
        self._owner = np.repeat(np.arange(len(self._paths)), [len(p) for p in self._paths])
        self._line_art = LineCollection(
            self._paths, linewidths=1, colors=colours, zorder=2, linestyles=["--" if d else "-" for d in dashed]
        )
        self.ax.add_collection(self._line_art, autolim=False)
        points = np.vstack(self._paths)
        self._line_marks = self.ax.scatter(*points.T, s=16, facecolor="white", linewidths=1, edgecolors="k", zorder=3)
        self.paint_lines(colours)

    def paint_lines(self, colours, widths=None):
        if self._line_art is None:
            return
        self._line_art.set_color(colours)
        self._line_art.set_linewidths(widths if widths is not None else [1] * len(self._paths))
        self._line_marks.set_edgecolors([colours[k] for k in self._owner])
        self.canvas.draw_idle()

    def draw_residuals(self, segments, texts):
        """Observations left out by the adjustment: (station, station, residual). Red positive, blue negative."""
        for art in self._residual_art:
            art.remove()
        self._residual_art = []
        if segments:
            paths = [np.column_stack(project([a.lat, b.lat], [a.lon, b.lon])) for a, b, _ in segments]
            colours = [POSITIVE if value > 0 else NEGATIVE for *_, value in segments]
            art = LineCollection(paths, colors=colours, linewidths=2.5, zorder=4)
            self.ax.add_collection(art, autolim=False)
            self._residual_art.append(art)
        keys = [Line2D([], [], color=c, linewidth=2.5) for c in (POSITIVE, NEGATIVE)]
        self._residual_art.append(
            self.ax.legend(
                keys, texts, loc="upper center", bbox_to_anchor=(0.5, -0.06), ncols=2, frameon=False, fontsize=10
            )
        )
        self.canvas.draw_idle()

    def zoom_to_line(self, index):
        x, y = self._paths[index].T
        width, height = max(np.ptp(x), 1e-6), max(np.ptp(y), 1e-6)
        box = self.ax.get_window_extent()
        ratio = box.width / max(box.height, 1)
        if width < height * ratio:
            width = height * ratio
        else:
            height = width / ratio
        centre_x, centre_y = (x.min() + x.max()) / 2, (y.min() + y.max()) / 2
        self.toolbar.push_current()
        self.ax.set_xlim(centre_x - 0.55 * width, centre_x + 0.55 * width)
        self.ax.set_ylim(centre_y - 0.55 * height, centre_y + 0.55 * height)
        self.toolbar.push_current()
        self.canvas.draw_idle()

    # ----------------------------------------------------------------- clicks
    def pick_once(self, action):
        """Call action(x, y) with the next click on the map (map coordinates)."""
        self._pick = action
        self.canvas.setCursor(Qt.CursorShape.CrossCursor)

    def _clicked(self, event):
        if self._pick is None or event.inaxes is not self.ax or self.toolbar.mode:
            return
        action, self._pick = self._pick, None
        self.canvas.unsetCursor()
        action(event.xdata, event.ydata)

    def _radius(self) -> float:
        """Distance of a click that still selects: 1/100 of the diagonal of the map now shown."""
        return math.hypot(np.ptp(self.ax.get_xlim()), np.ptp(self.ax.get_ylim())) / 100

    def station_at(self, x, y):
        """Nearest station to a click, or None."""
        if not self.stations:
            return None
        points = np.column_stack(project([s.lat for s in self.stations], [s.lon for s in self.stations]))
        distance = np.hypot(points[:, 0] - x, points[:, 1] - y)
        nearest = int(np.argmin(distance))
        return self.stations[nearest] if distance[nearest] <= self._radius() else None

    def line_at(self, x, y) -> int | None:
        """Nearest line to a click, or None."""
        best, chosen = self._radius(), None
        for k, path in enumerate(self._paths):
            start, step = path[:-1], np.diff(path, axis=0)
            length = np.maximum((step**2).sum(axis=1), 1e-30)
            t = np.clip(((np.array([x, y]) - start) * step).sum(axis=1) / length, 0, 1)
            distance = np.hypot(*(start + t[:, None] * step - (x, y)).T).min(initial=np.inf)
            if distance <= best:
                best, chosen = distance, k
        return chosen
