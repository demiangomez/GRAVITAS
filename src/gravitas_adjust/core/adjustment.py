"""Network adjustment (MATLAB classes CssNetwork and CssAdjustment).

The gravity differences of all the lines are the observations; the absolute gravity (AG) stations enter as weighted
constraints. Observations with large residuals lose weight in each iteration until the chi-square test passes.
"""

from __future__ import annotations

import copy as _copy
import math
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve
from scipy.linalg.lapack import dpocon
from scipy.sparse.csgraph import connected_components
from scipy.stats import chi2

from .errors import GravitasError
from .station import Station

OUTLIER_LIMIT = 2.5  # times the standard deviation of all the residuals
MAX_ITERATIONS = 10
# Reciprocal condition number of the normal equations (each unknown with its own scale). It was above 1e-5 in the real
# networks and in the example. With one AG station of 3000 mGal it is 4e-14 and the uncertainty is wrong by 0.1 %; with
# 1e5 mGal it is 1e-16 and the uncertainty is wrong by 44 %, and only some computers stop by themselves.
WORST_CONDITION = 1e-13


def _std(values) -> float:
    """Standard deviation with n-1, and with the results of MATLAB for no values (NaN) and one value (0)."""
    values = np.asarray(values, dtype=float)
    if values.size == 0:
        return float("nan")
    return 0.0 if values.size == 1 else float(np.std(values, ddof=1))


@dataclass
class Difference:
    """One gravity difference of the network: second station minus first station."""

    second: str
    first: str
    value: float
    instrument: str
    line_name: str
    line_index: int


class Network:
    """Connections between stations."""

    def __init__(self, station_names, differences):
        self.names = sorted(station_names)
        index = {name: k for k, name in enumerate(self.names)}
        a = np.array([index[d.second] for d in differences], dtype=int)
        b = np.array([index[d.first] for d in differences], dtype=int)
        n = len(self.names)
        counts = sparse.coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n)).tocsr()
        self.adjacency = (counts + counts.T).tocsr()

    def nodes(self) -> list[str]:
        """Stations joined to three or more stations."""
        degree = np.diff(self.adjacency.indptr)
        return [self.names[k] for k in np.flatnonzero(degree >= 3)]

    def orphans(self, ag_names) -> list[str]:
        """Stations in parts of the network without any of the AG stations."""
        if not self.names:
            return []
        count, label = connected_components(self.adjacency, directed=False)
        if count <= 1:
            return []
        ag_names = set(ag_names)
        tied = {label[k] for k, name in enumerate(self.names) if name in ag_names}
        groups: dict[int, list[str]] = {}
        for k, name in enumerate(self.names):
            groups.setdefault(label[k], []).append(name)
        return [name for part, names in groups.items() if part not in tied for name in names]


def check_values(constraints) -> None:
    """Every AG station needs a value and an uncertainty."""
    def bad(value):
        return value is None or math.isnan(value)

    missing = [c.name for c in constraints if bad(c.absolute_g) or bad(c.uncertainty) or c.uncertainty <= 0]
    if missing:
        raise GravitasError(
            "missingAG",
            f"Absolute gravity value or uncertainty missing for: {', '.join(missing)}. Enter them in the absolute "
            "gravity window before adjusting.",
        )


class Adjustment:
    """Design of the network from its lines; invert() returns a new object with the results."""

    def __init__(self, lines, stations: list[Station]):
        self.lines = list(lines)
        self.stations = list(stations)
        self.names = sorted(s.name for s in self.stations)
        self.warnings: list[str] = []
        self._build_design()

    # ------------------------------------------------------------------ design
    def _build_design(self) -> None:
        known = {name: k for k, name in enumerate(self.names)}
        self.instruments = sorted({name for line in self.lines for name in line.instruments})
        line_residuals = {name: [] for name in self.instruments}
        self.differences: list[Difference] = []
        for line_index, line in enumerate(self.lines):
            for j, instrument in enumerate(line.instruments):
                design, deltas = line.design[j], line.deltas[j]
                if design.shape[0] == 0 or np.any(np.isnan(deltas)):
                    continue
                missing = sorted({s.name for s in line.stations} - known.keys())
                if missing:
                    raise GravitasError(
                        "missingBenchmark",
                        f"Gravity line {line.line_name} uses station(s) {', '.join(missing)} that are not in the project "
                        "database. Add them in the benchmark window or correct the line.",
                    )
                if len(deltas) != design.shape[0]:
                    raise GravitasError("lineSize", f"problem with {line.line_name}")
                values = line.residuals[j]
                line_residuals[instrument].extend(values[~np.isnan(values)])
                for (second, first), value in zip(line.delta_names(j), deltas):
                    self.differences.append(
                        Difference(second, first, float(value), instrument, line.line_name, line_index)
                    )
        self.line_residuals = {name: np.array(values) for name, values in line_residuals.items()}
        self.apriori_sigmas = {name: _std(values) for name, values in self.line_residuals.items()}
        rows = np.arange(len(self.differences))
        second = np.array([known[d.second] for d in self.differences], dtype=int)
        first = np.array([known[d.first] for d in self.differences], dtype=int)
        shape = (len(rows), len(self.names))
        ones = np.ones(len(rows))
        self.design = (
            sparse.csr_matrix((ones, (rows, second)), shape=shape)
            - sparse.csr_matrix((ones, (rows, first)), shape=shape)
        ).tocsr()
        self.values = np.array([d.value for d in self.differences])
        self.instrument_of = np.array([d.instrument for d in self.differences], dtype=object)
        self.network = Network(self.names, self.differences)

    # --------------------------------------------------------------- inversion
    def invert(self, constraints: list[Station]) -> "Adjustment":
        """Adjust with these AG stations. The design is shared, so one object serves many inversions."""
        new = _copy.copy(self)
        new.warnings = []
        new.constraints = list(constraints)
        new._check(new.constraints)
        orphans = self.network.orphans(c.name for c in constraints)
        new.orphans = orphans
        if orphans:
            new.warnings.append(
                f"{len(orphans)} station(s) are not tied to any active AG station (they are in a separate part of the "
                "network or only in switched-off gravity lines); they are left out of the adjustment (no gravity value): "
                + ", ".join(orphans[:30])
            )
        left_out = set(orphans)
        columns = [k for k, name in enumerate(self.names) if name not in left_out]
        used_names = [self.names[k] for k in columns]
        position = {name: k for k, name in enumerate(used_names)}

        design = self.design[:, columns]
        used_rows = np.diff(design.indptr) > 0
        redundancy = int(used_rows.sum()) - len(columns) + len(constraints)
        if redundancy <= 0:
            raise GravitasError(
                "noRedundancy",
                f"The network has no redundancy (degrees of freedom = {redundancy}): every gravity difference is needed "
                "to reach a station, so the uncertainties cannot be estimated. Add gravity lines that close loops, more "
                "gravimeters, or more AG stations.",
            )
        rows = np.flatnonzero(used_rows)
        sigma = np.array([self.apriori_sigmas[name] for name in self.instrument_of[rows]], dtype=float)
        ag_index = np.array([position[c.name] for c in constraints])
        ag_value = np.array([c.absolute_g for c in constraints], dtype=float)
        ag_weight = 1 / np.array([c.uncertainty for c in constraints], dtype=float) ** 2
        try:
            result = _reweighted_least_squares(
                design[rows], self.values[rows], 1 / sigma**2, ag_index, ag_value, ag_weight, redundancy
            )
        except np.linalg.LinAlgError:
            self._cannot_be_solved(constraints, set(self.instrument_of[rows]))
        gravity, gravity_sigma, residual, accepted, observation_sigma = result[:5]
        new.sigma_0, new.chi2_pass, new.iterations, new.log = result[5:]
        new.dof = redundancy
        if not new.chi2_pass:
            new.warnings.append(
                f"The adjustment did not pass the chi-square test after {new.iterations} reweighting iterations "
                f"(variance of unit weight {new.sigma_0:.3f}, degrees of freedom {new.dof}). The uncertainties may not "
                "be reliable; check the outliers and the gravity lines with large residuals."
            )

        # results in the order of the stations of the project; NaN for stations left out
        new.gravity = np.array([gravity[position[s.name]] if s.name in position else np.nan for s in self.stations])
        new.gravity_sigma = np.array(
            [gravity_sigma[position[s.name]] if s.name in position else np.nan for s in self.stations]
        )
        new.residuals = np.full(len(self.differences), np.nan)
        new.residuals[rows] = residual
        new.accepted = np.zeros(len(self.differences), dtype=bool)  # False: outlier or not used
        new.accepted[rows] = accepted
        new.aposteriori_sigmas = {}
        for name in self.instruments:
            values = observation_sigma[accepted & (self.instrument_of[rows] == name)]
            new.aposteriori_sigmas[name] = float(np.mean(values)) if len(values) else float("nan")
        return new

    def _cannot_be_solved(self, constraints, instruments) -> None:
        """The weights are so different that the numbers of the computer do not have digits for all of them."""
        stations = ", ".join(f"{c.name} {c.uncertainty:g}" for c in constraints)
        gravimeters = ", ".join(f"{name} {self.apriori_sigmas[name]:.3g}" for name in sorted(instruments))
        raise GravitasError(
            "notSolvable",
            "The network cannot be adjusted because some uncertainties are far too large or too small compared with the "
            f"others. AG stations (mGal): {stations}. Gravimeters, from the residuals of their gravity lines (mGal): "
            f"{gravimeters}. AG uncertainties are usually a few microGal (0.002 mGal): correct them in the absolute "
            "gravity window. For a gravimeter, check the readings and the calibration of its gravity lines.",
        )

    def _check(self, constraints) -> None:
        """Stop with a message that says what to correct, or add a warning."""
        check_values(constraints)
        if not constraints:
            raise GravitasError(
                "noAG",
                "No absolute gravity (AG) station is active. At least one AG station is needed to fix the gravity level "
                "of the network. Activate an AG station in the list of the adjustment window (double-click) or add one "
                "in the absolute gravity window.",
            )
        known = set(self.names)
        hints = []
        for c in constraints:
            if c.name not in known:
                similar = [name for name in self.names if name.lower() == c.name.lower()]
                hints.append(f"{c.name} (the database has {similar[0]})" if similar else c.name)
        if hints:
            raise GravitasError(
                "agNotFound",
                f"AG station(s) not found among the stations of the project: {', '.join(hints)}. Names must match "
                "exactly, including capitals. Correct the AG list in the absolute gravity window.",
            )
        # surface gravity in mGal: WGS84 normal gravity from equator to pole, up to 9000 m, plus or minus 500 mGal
        low = 978032.5 - 0.3086 * 9000 - 500
        high = 983218.5 + 500
        outside = [f"{c.name} = {c.absolute_g:g}" for c in constraints if c.absolute_g < low or c.absolute_g > high]
        if outside:
            raise GravitasError(
                "agUnits",
                f"AG value(s) outside the range of surface gravity in mGal ({low:.0f} to {high:.0f}): "
                f"{', '.join(outside)}. Enter AG values in mGal (for example 979812.345, not 9.79812345 m/s^2).",
            )
        large = [f"{c.name} = {c.uncertainty:g} mGal" for c in constraints if c.uncertainty > 0.1]
        if large:
            self.warnings.append(
                f"AG uncertainty larger than 0.1 mGal for {', '.join(large)}. AG uncertainties are usually a few "
                "microGal (0.002 mGal); check that they were entered in mGal."
            )
        for name in self.instruments:
            count = len(self.line_residuals[name])
            sigma = self.apriori_sigmas[name]
            if np.any(self.instrument_of == name) and (count < 2 or not sigma > 1e-6):
                uses = [line.line_name for line in self.lines if name in line.instruments]
                raise GravitasError(
                    "aprioriSigma",
                    f"The a priori uncertainty of gravimeter {name} cannot be estimated (it is {sigma:g} mGal from {count} "
                    "gravity line residual(s)). This happens when the gravimeter is used only in lines without redundancy "
                    "(for example a two-way line with two stations). Add gravity lines with more stations for this "
                    "gravimeter or switch off its lines (double-click them in the list of lines of this window): "
                    f"{', '.join(uses)}.",
                )


def _factorize(normal):
    """Cholesky factorization; LinAlgError also when it exists but the digits of the solution would be lost."""
    scale = 1 / np.sqrt(np.diag(normal))
    scaled = normal * scale[:, None] * scale
    condition, _ = dpocon(cho_factor(scaled, lower=True)[0], np.abs(scaled).sum(axis=0).max(), uplo="L")
    if not condition > WORST_CONDITION:
        raise np.linalg.LinAlgError(f"reciprocal condition number {condition:.1e}")
    return cho_factor(normal, lower=True)


def _reweighted_least_squares(design, data, weight, ag_index, ag_value, ag_weight, dof):
    """Least squares with weighted constraints; the weights of outliers are reduced until the chi-square test passes."""
    apriori_weight = weight
    n = design.shape[1]
    # gravity values near the mean of the AG stations keep all their digits
    reference = float(np.mean(ag_value))
    ag_reduced = ag_value - reference
    low, high = chi2.ppf(0.05 / 2, dof), chi2.ppf(1 - 0.05 / 2, dof)
    factor, iteration, passed, log = 1.0, 0, False, []
    while not passed and iteration < MAX_ITERATIONS:
        iteration += 1
        normal = (design.T @ design.multiply(weight[:, None]).tocsr()).toarray()
        right = design.T @ (weight * data)
        np.add.at(normal, (ag_index, ag_index), ag_weight)
        np.add.at(right, ag_index, ag_weight * ag_reduced)
        factorization = _factorize(normal)
        solution = cho_solve(factorization, right)
        residual = data - design @ solution
        ag_residual = ag_reduced - solution[ag_index]
        sigma_0 = math.sqrt((residual @ (weight * residual) + ag_residual @ (ag_weight * ag_residual)) / dof)
        factor *= sigma_0
        spread = _std(residual)
        ratio = np.abs(residual / spread)
        good = ratio <= OUTLIER_LIMIT
        statistic = sigma_0**2 * dof
        passed = not (statistic < low or statistic > high)
        sign = "" if passed else ("\u25b2" if sigma_0 < 1 else "\u25bc")
        log.append(
            f"Iteration: {iteration} std residuals: {_std(residual[good]):.3f} variance of unit weight: {sigma_0:.3f}{sign}"
        )
        used_weight = weight
        if not passed:
            down = np.ones(len(residual))
            down[~good] = 1 / 10.0 ** (OUTLIER_LIMIT - ratio[~good])
            down[down > 100] = 100
            weight = apriori_weight / (factor * down) ** 2
    # MATLAB computes the uncertainties with the weights left by the last iteration, also when the test did not pass
    if not passed:
        normal = (design.T @ design.multiply(weight[:, None]).tocsr()).toarray()
        np.add.at(normal, (ag_index, ag_index), ag_weight)
        factorization = _factorize(normal)
        used_weight = weight
    covariance = np.diag(cho_solve(factorization, np.eye(n)))
    if passed:
        log.append("Passed Chi square test. Done adjusting.")
    else:
        log.append(f"Did NOT pass the Chi square test after {iteration} iterations. Done adjusting.")
    return (
        solution + reference,
        sigma_0 * np.sqrt(covariance),
        residual,
        good,
        1 / np.sqrt(used_weight),
        sigma_0,
        passed,
        iteration,
        log,
    )
