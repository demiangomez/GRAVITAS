"""Graphs of the lines, the residuals, the LOOCV, the network and the comparison of solutions."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from matplotlib import rc_context, rcParamsDefault
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.dates import AutoDateLocator, ConciseDateFormatter, date2num
from matplotlib.figure import Figure
from matplotlib.textpath import TextPath
from matplotlib.transforms import ScaledTranslation
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import QFrame, QMainWindow, QScrollArea
from scipy.stats import norm

from ..core.distance import geodesic_distance
from . import theme
from .common import keep_on_screen, waiting
from .map_view import degree_ticks, most_ticks, not_a_strip

STYLES = ("-", "--", ":", "-.")
GRAVITY, RESIDUAL, LIMIT = theme.GRAVITY, theme.RESIDUAL, theme.LIMIT
BAR = {"color": theme.GREY, "edgecolor": theme.SECONDARY, "linewidth": 0.6}
GRID = {"linewidth": 0.8, "color": theme.HOVER}
ROW_HEIGHT = 230  # of the graph of a gravimeter, in a window with several
CURVE = {"marker": "o", "mfc": "none", "ms": 5, "lw": 1}


class _Canvas(FigureCanvasQTAgg):
    def wheelEvent(self, event):
        event.ignore()  # the wheel moves the scroll bar of the window


class PlotWindow(QMainWindow):
    """Window with one figure and the toolbar to zoom, pan and save it."""

    def __init__(self, title, size=(900, 550), parent=None):
        super().__init__(parent, Qt.WindowType.Window)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setWindowTitle(title)
        self.figure = Figure(layout="constrained")
        self.canvas = _Canvas(self.figure)
        area = QScrollArea()  # for the figures with a graph for each gravimeter
        area.setFrameShape(QFrame.Shape.NoFrame)
        area.setWidgetResizable(True)
        area.setWidget(self.canvas)
        self.setCentralWidget(area)
        self.addToolBar(theme.graph_toolbar(self.canvas, self))
        self.resize(*size)

    def showEvent(self, event):
        super().showEvent(event)
        if not event.spontaneous():  # after the system has put the frame
            QTimer.singleShot(0, self, lambda: keep_on_screen(self))

    def closeEvent(self, event):
        if waiting.questions:
            event.ignore()
        else:
            super().closeEvent(event)


# ----------------------------------------------------------------------- lines
def with_inactive(values, status):
    """Repeat the previous value at the stations switched off, and give the points to cross out."""
    values, crosses = list(values), []
    for position in np.flatnonzero(~np.asarray(status, dtype=bool)):
        if position == 0:
            values.insert(0, values[0])
            height = values[0]
        elif position == len(status) - 1 or len(values) < position:
            values.append(values[-1])
            height = values[-1]
        else:
            values.insert(position, values[position - 1])
            height = values[position - 1]
        crosses.append((position, height))
    return np.array(values, dtype=float), crosses


def _legend_above(ax, **options):
    """Legend over the title. The distance is in points, so they do not touch in a low graph either."""
    options.setdefault("ncols", min(max(len(ax.get_legend_handles_labels()[0]), 1), 6))
    over_title = ax.transAxes + ScaledTranslation(0, 21 / 72, ax.figure.dpi_scale_trans)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1), bbox_transform=over_title, borderaxespad=0, borderpad=0,
              frameon=False, fontsize=9, **options)


def _spread(positions, gap):
    """The same positions (in order), moved as little as needed to leave a gap between them."""
    placed = []
    for p in positions:
        placed.append(max(p, placed[-1] + gap) if placed else p)
    for k in range(len(placed) - 1, -1, -1):  # the last ones do not go out of the graph
        placed[k] = min(placed[k], positions[-1] if k == len(placed) - 1 else placed[k + 1] - gap)
    return placed


def _station_names_under(ax, visits):
    """Names of the stations under the graph at their times, and the hours under the names. visits: [(time, name)]."""
    visits = sorted((date2num(time), name) for time, name in visits)
    gap = 0.014 * max(visits[-1][0] - visits[0][0], 1e-6)
    groups = []
    for time, name in visits:  # the last station forward is the first one in reverse: one name
        if groups and groups[-1][1] == name and time - groups[-1][0] < gap:
            continue
        groups.append((time, name))
    for x, (_, name) in zip(_spread([time for time, _ in groups], gap), groups):
        ax.annotate(name, (x, 0), xycoords=("data", "axes fraction"), xytext=(0, -4), textcoords="offset points",
                    rotation=90, fontsize=9, ha="center", va="top", annotation_clip=True)
    longest = max(TextPath((0, 0), name, size=9).get_extents().width for _, name in groups)
    ax.tick_params(axis="x", pad=longest + 8)


def _station_axis(ax, names):
    ax.set_xticks(range(len(names)), names, rotation=25, ha="right", rotation_mode="anchor")
    ax.set_xlim(0, max(len(names) - 1, 1))
    ax.grid(True, **GRID)


def _steps(ax, values, style, **options):
    return ax.step(np.arange(len(values) + 1), np.append(values, values[-1]), style, where="post", **CURVE, **options)


def plot_deltas(ax, line, instrument, sigma=0.1):
    """Gravity differences (left axis) and residuals (right axis) of a gravimeter."""
    i = line.instruments.index(instrument)
    title = f"Deltas and Residuals - Instrument: {instrument}"
    names = [s.name for s in line.stations]
    if not line.status[i].any() or not np.isfinite(line.deltas[i]).any():
        ax.set_title(f"{title} (NO OBSERVATIONS)" if not line.status[i].any() else title, fontsize=11)
        _station_axis(ax, names)
        return
    deltas, crosses = with_inactive(line.deltas[i], line.status[i])
    residuals, residual_crosses = with_inactive(line.residuals[i], line.status[i])
    right = ax.twinx()
    handles = _steps(ax, deltas, "-", color=GRAVITY, label="Deltas")
    handles += _steps(right, residuals, "--", color=RESIDUAL, label="Residuals")
    handles.append(right.axhline(3 * sigma, color=LIMIT, ls="--", lw=1, label="3σ limit"))
    right.axhline(-3 * sigma, color=LIMIT, ls="--", lw=1)
    for axis, points in ((ax, crosses), (right, residual_crosses)):
        if points:
            axis.plot(*zip(*points), "x", color=LIMIT, ms=9)
    ax.set_ylabel("Delta G [mGal]")
    right.set_ylabel("Residuals [mGal]", color=RESIDUAL)
    right.tick_params(axis="y", colors=RESIDUAL)
    ax.set_title(f"{title} (drift rate: {line.drifts[i]:.4f} mGal/h)", fontsize=11)
    _station_axis(ax, names)
    _legend_above(ax, handles=handles, ncols=3)


def plot_comparison(ax, line):
    """Gravity differences of all the gravimeters of a line."""
    used = [i for i in range(len(line.instruments)) if line.status[i].any()]
    for k, i in enumerate(used):
        deltas, crosses = with_inactive(line.deltas[i], line.status[i])
        _steps(ax, deltas, STYLES[k % 4], label=line.instruments[i])
        if crosses:
            ax.plot(*zip(*crosses), "x", color=LIMIT, ms=9)
    if used:
        _legend_above(ax)
    ax.set_title("Instruments Delta Comparison", fontsize=11)
    ax.set_ylabel("Delta G [mGal]")
    _station_axis(ax, [s.name for s in line.stations])


def _heading(line, i):
    detail = f"drift rate: {line.drifts[i]:.4f} mGal/h" if line.status[i].any() else "NO OBSERVATIONS"
    return f"Observations - Instrument: {line.instruments[i]} ({detail})"


def _by_direction(line, instrument, wanted=None):
    for direction in line.directions:
        found = line.select(instrument, direction, include_inactive=True)
        if found and (wanted is None or direction == wanted):
            yield direction, found


def plot_raw(ax, line, instrument):
    """Reduced gravity at each station, one curve per direction."""
    names = [s.name for s in line.stations]
    curves = 0
    for k, (direction, found) in enumerate(_by_direction(line, instrument)):
        found = found if direction == line.default_direction else found[::-1]
        x = [names.index(o.station.name) for o in found]
        ax.plot(x, [o.reduced_g for o in found], STYLES[k % 4], label=direction.label, **CURVE)
        off = [(a, o.reduced_g) for a, o in zip(x, found) if not line.is_active(o)]
        if off:
            ax.plot(*zip(*off), "x", color=LIMIT, ms=9)
        curves += 1
    if curves:
        _legend_above(ax)
    ax.set_title(_heading(line, line.instruments.index(instrument)), fontsize=11)
    ax.set_ylabel("Delta G [mGal]")
    _station_axis(ax, names)


def plot_line_time(ax, line, instrument, direction=None):
    """Distance along the line against time, with the speed between stations."""
    visits, speeds, farthest = [], [], 0
    for k, (way, found) in enumerate(_by_direction(line, instrument, direction)):
        steps = [
            geodesic_distance(a.station.lat, a.station.lon, b.station.lat, b.station.lon) / 1000
            for a, b in zip(found, found[1:])
        ]
        distance, times = np.concatenate([[0], np.cumsum(steps)]), [o.timestamp for o in found]
        if way != line.default_direction:  # the return trip comes back to the first station
            distance = distance[-1] - distance
        ax.plot(times, distance, STYLES[k % 4], label=way.label, **CURVE)
        ax.vlines(times, 0, distance, colors=theme.TERTIARY, linestyles=":", linewidth=0.8)
        far = 0.6 * max(distance, default=0)
        for a, b, d0, d1 in zip(times, times[1:], distance, distance[1:]):
            hours = abs((b - a).total_seconds()) / 3600
            if hours > 0:
                over = (d0 + d1) / 2 < far  # the highest ones go under the line: they do not reach the title
                side = "right" if (d1 >= d0) == over else "left"  # the free side of the line
                place = date2num(a + (b - a) / 2), (d0 + d1) / 2
                speeds.append((hours, f"{abs(d1 - d0) / hours:.0f} km/h", place, side, "bottom" if over else "top"))
        for o, d in zip(found, distance):
            visits.append((o.timestamp, o.station.name))
            if not line.is_active(o):
                ax.plot([o.timestamp], [d], "x", color=LIMIT, ms=9)
        farthest = max(farthest, *distance)
    if visits:
        _legend_above(ax)
        _station_names_under(ax, visits)
        taken, gap = [], 0.028 * (date2num(max(t for t, _ in visits)) - date2num(min(t for t, _ in visits)))
        for _, text, place, side, height in sorted(speeds, reverse=True):  # of two in the same place, the longest way
            if all(abs(place[0] - x) > gap or abs(place[1] - y) > 0.6 * farthest for x, y in taken):
                ax.annotate(text, place, rotation=90, fontsize=8, ha=side, va=height)
                taken.append(place)
        locator = AutoDateLocator()
        ax.xaxis.set_major_locator(locator)
        ax.xaxis.set_major_formatter(ConciseDateFormatter(locator))
        if farthest > 0:
            ax.set_ylim(-0.04 * farthest, 1.15 * farthest)
    ax.set_title(_heading(line, line.instruments.index(instrument)), fontsize=11)
    ax.set_ylabel("Distance [km]")
    ax.set_xlabel("Observation Time Stamp [UTC]")
    ax.grid(True, **GRID)


def draw_line_information(figure, line, kind, sigma):
    """All the gravimeters of a line: 'deltas', 'time' or 'compare'."""
    figure.clear()
    n = len(line.instruments)
    if figure.canvas is not None and hasattr(figure.canvas, "setMinimumHeight"):
        figure.canvas.setMinimumSize(1000 if kind == "deltas" else 0, 0 if kind == "compare" else ROW_HEIGHT * n)
    if kind == "compare":
        plot_comparison(figure.add_subplot(), line)
        return
    for k, instrument in enumerate(line.instruments):
        if kind == "time":
            ax = figure.add_subplot(n, 1, k + 1)
            plot_line_time(ax, line, instrument)
            if k and ax.get_legend():  # one legend and one name of the axis for all: the height is for the graphs
                ax.get_legend().remove()
            if k < n - 1:
                ax.set_xlabel("")
        else:
            plot_deltas(figure.add_subplot(n, 2, 2 * k + 1), line, instrument, sigma)
            plot_raw(figure.add_subplot(n, 2, 2 * k + 2), line, instrument)


# ------------------------------------------------------------------ histograms
def histogram(ax, values, bins=None):
    """Histogram with the normal curve of the same mean and standard deviation (histfit)."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return
    _, edges, _ = ax.hist(values, bins=bins or int(np.ceil(np.sqrt(len(values)))), **BAR)
    sigma = np.std(values, ddof=1) if len(values) > 1 else 0
    if sigma > 0:
        x = np.linspace(values.mean() - 3 * sigma, values.mean() + 3 * sigma, 200)
        ax.plot(x, norm.pdf(x, values.mean(), sigma) * len(values) * (edges[1] - edges[0]), color=LIMIT, lw=1.5)
    ax.grid(True, **GRID)
    ax.set_ylabel("Count")


def residuals_figure(figure, residuals, accepted):
    left, right = figure.subplots(1, 2)
    kept = residuals[accepted]
    histogram(left, kept)
    left.set_title(f"(a) Outliers removed. Total count: {len(kept)}", fontsize=11)
    histogram(right, residuals)
    right.set_title(f"(b) With outliers. Total count: {len(residuals)}", fontsize=11)
    for ax in (left, right):
        ax.set_xlabel("Residual [mGal]")


# ----------------------------------------------------------------------- LOOCV
def loocv_figure(figure, results):
    """Residual of each AG station with its 95 % interval, and box plot of the residuals, with the look of the papers."""
    names = ("axes.edgecolor", "axes.labelcolor", "xtick.color", "ytick.color", "text.color", "axes.titlecolor")
    with rc_context({name: rcParamsDefault[name] for name in names}):
        _loocv_figure(figure, results)


def _loocv_figure(figure, results):
    dark, grey, inside_colour, outside_colour = "0.1", "0.5", "#00aeeb", "#facc12"
    axes = figure.subplots(1, 2, sharey=True, width_ratios=[3, 1])
    names, good, values = [], 0, []
    for k, r in enumerate(results, start=1):
        usable = r.estimable and np.isfinite(r.residual)
        names.append(r.station.upper() + ("*" if r.changes != "none" else "") + ("" if usable else " (n/e)"))
        if usable:
            values.append(r.residual)
            good += bool(r.within_95)
            colour = inside_colour if r.within_95 else outside_colour
            axes[0].errorbar(k, r.residual, 2 * r.uncertainty, fmt="s", ms=6, lw=0.8, capsize=3, color=colour)
    for ax in axes:
        ax.axhline(0, ls="--", color=dark, lw=0.6)
        ax.grid(True, linewidth=0.5, alpha=0.5, color=rcParamsDefault["grid.color"])
    axes[0].set_xticks(range(1, len(names) + 1), names, rotation=90)
    axes[0].set_xlim(0.5, len(names) + 0.5)
    axes[0].set_xlabel("Absolute gravity station")
    axes[0].set_ylabel("Residual g(AG) − g(estimated) [mGal]")
    heading = f"LOOCV: {good} of {len(values)} residuals within the 95% interval (±2σ)"
    if len(values) < len(results):
        heading += f"; {len(results) - len(values)} not estimable (n/e)"
    axes[0].set_title(heading, fontsize=11)
    if values:
        axes[1].boxplot(values, widths=0.5, boxprops={"color": grey}, medianprops={"color": dark})
        spread = np.std(values, ddof=1) if len(values) > 1 else 0
        rms = np.sqrt(np.mean(np.square(values)))
        axes[1].set_title(f"mean {np.mean(values):.3f}\nstd {spread:.3f}\nRMS {rms:.3f} mGal", fontsize=11)
    axes[1].set_xticks([])


# --------------------------------------------------------------------- network
def network_figure(figure, network, ag_names):
    """Connections between the stations in layers from the AG stations; thicker lines have more observations."""
    from scipy.sparse.csgraph import dijkstra

    ax = figure.add_subplot()
    ax.set_axis_off()
    names, n = list(network.names), len(network.names)
    if not n:
        return
    ag_names = set(ag_names)
    graph = network.adjacency.tocsr()
    sources = [k for k, name in enumerate(names) if name in ag_names] or [0]
    layer = dijkstra(graph, directed=False, unweighted=True, indices=sources, min_only=True)
    reached = np.isfinite(layer)
    layer[~reached] = layer[reached].max(initial=0) + 1
    layer = layer.astype(int)
    height = np.zeros(n)
    for level in range(layer.max() + 1):
        members = np.flatnonzero(layer == level)
        centre = []
        for k in members:  # near the stations of the previous layer, so that fewer lines cross
            near = graph[[k]].indices
            near = near[layer[near] < level]
            centre.append(height[near].mean() if len(near) else 0.5)
        order = members[np.argsort(centre, kind="stable")]
        height[order] = (np.arange(len(order)) + 0.5) / max(len(order), 1)
    edges = graph.tocoo()
    largest = edges.data.max(initial=1)
    for a, b, weight in zip(edges.row, edges.col, edges.data):
        if a < b:
            ax.plot(layer[[a, b]], height[[a, b]], color=GRAVITY, lw=5 * weight / largest, alpha=0.6, zorder=1)
    absolute = np.array([name in ag_names for name in names])
    ax.scatter(layer[~absolute], height[~absolute], s=14, color=GRAVITY, zorder=2)
    ax.scatter(layer[absolute], height[absolute], s=60, color=theme.ABSOLUTE, zorder=3)
    for k, name in enumerate(names):
        ax.annotate(name, (layer[k], height[k]), xytext=(6 if absolute[k] else 3, 3), textcoords="offset points",
                    fontsize=8 if n < 300 else 5)


# ------------------------------------------------------- comparison of solutions
def _station_map(ax, rows, values, colours, limits, extent):
    lat, lon = np.array([(r.lat, r.lon) for r in extent]).T
    margin = max(0.1, 0.05 * max(np.ptp(lat), np.ptp(lon)))
    points = ax.scatter(
        [r.lon for r in rows], [r.lat for r in rows], c=values, s=25, cmap=colours, vmin=limits[0], vmax=limits[1],
        edgecolors="0.3", linewidths=0.5,
    )
    ax.set_facecolor("0.85")
    limits = not_a_strip((lat.min() - margin, lat.max() + margin), (lon.min() - margin, lon.max() + margin))
    ax.set_ylim(limits[0])
    ax.set_xlim(limits[1])
    ax.set_aspect(1 / np.cos(np.radians(lat.mean())))
    most_lon, most_lat = most_ticks(np.ptp(ax.get_xlim()) * np.cos(np.radians(lat.mean())) / np.ptp(ax.get_ylim()))
    ax.set_xticks(*degree_ticks(ax.get_xlim(), "lon", most_lon))
    ax.set_yticks(*degree_ticks(ax.get_ylim(), "lat", most_lat))
    ax.grid(True, **GRID)
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    return points


def comparison_figures(comparison):
    """[(title, size, function that draws on a figure)] for the three figures of a comparison."""
    common = sorted(comparison.common, key=lambda c: c.station)
    pair = f"old {Path(comparison.old_file).name}, new {Path(comparison.new_file).name}"

    def difference(figure):
        dg = np.array([c.dg for c in common])
        left, right = figure.subplots(1, 2)
        left.hist(dg, bins="auto", **BAR)
        left.grid(True, **GRID)
        left.set_xlabel("Gravity old minus new (mGal)")
        left.set_ylabel("Number of stations")
        left.set_title(
            f"{len(common)} stations in both solutions\nmean {dg.mean():.3f}, RMS {np.sqrt(np.mean(dg**2)):.3f}, "
            f"max |difference| {np.abs(dg).max():.3f} mGal",
            fontsize=11,
        )
        limit = np.abs(dg).max() or 1e-3
        points = _station_map(right, common, dg, "bwr", (-limit, limit), common)
        figure.colorbar(points, ax=right, label="Gravity old minus new (mGal)")
        right.set_title("Map of the difference", fontsize=11)
        figure.suptitle(pair, fontsize=11)

    def by_station(figure):
        axes = figure.subplots(1, 4)
        columns = (
            ("Gravity", "dg", theme.GRAVITY), ("Uncertainty", "dsigma", theme.UNCERTAINTY),
            ("Free-air anomaly", "dfree_air", theme.FREE_AIR), ("Bouguer anomaly", "dbouguer", theme.BOUGUER),
        )
        for ax, (title, name, colour) in zip(axes, columns):
            ax.plot([getattr(c, name) for c in common], ".-", lw=0.7, color=colour)
            ax.set_title(title, fontsize=11)
            ax.set_xlabel("Station (alphabetical)")
            ax.grid(True, **GRID)
        axes[0].set_ylabel("Old minus new (mGal)")
        figure.suptitle(pair, fontsize=11)

    def uncertainty(figure):
        old, new = (
            [r for r in rows if np.isfinite([r.lat, r.lon, r.sigma]).all()]
            for rows in (comparison.old, comparison.new)
        )
        sigma = [r.sigma for r in old + new]
        limits = min(sigma), max(sigma) if max(sigma) > min(sigma) else min(sigma) + 1e-3
        axes = figure.subplots(1, 2)
        titles = (
            f"Old solution: {len(old)} stations",
            f"New solution: {len(new)} stations\n{len(comparison.added_in_new)} added, "
            f"{len(comparison.missing_in_new)} missing",
        )
        for ax, rows, title in zip(axes, (old, new), titles):
            points = _station_map(ax, rows, [r.sigma for r in rows], "hot_r", limits, old + new)
            ax.set_title(title, fontsize=11)
        figure.colorbar(points, ax=axes, label="Uncertainty (mGal)")
        figure.suptitle(pair, fontsize=11)

    return [
        ("Gravity difference old minus new", (1000, 520), difference),
        ("Differences station by station", (1150, 420), by_station),
        ("Uncertainty of both solutions", (1000, 560), uncertainty),
    ]
