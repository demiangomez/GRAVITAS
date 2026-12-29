"""Comparison of two solutions of a network (MATLAB gravitas_compare_solutions). Differences are old minus new."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from ..io.solution import SolutionRow, read_solution
from .errors import GravitasError


@dataclass
class CommonStation:
    station: str
    lat: float
    lon: float
    g_old: float
    g_new: float
    sigma_old: float
    sigma_new: float
    dfree_air: float
    dbouguer: float

    @property
    def dg(self) -> float:
        return self.g_old - self.g_new

    @property
    def dsigma(self) -> float:
        return self.sigma_old - self.sigma_new


@dataclass
class Comparison:
    old_file: str
    new_file: str
    threshold: float
    old: list[SolutionRow]
    new: list[SolutionRow]
    common: list[CommonStation] = field(default_factory=list)
    missing_in_new: list[str] = field(default_factory=list)
    added_in_new: list[str] = field(default_factory=list)

    @property
    def large(self) -> list[CommonStation]:
        return sorted((c for c in self.common if abs(c.dg) > self.threshold), key=lambda c: -abs(c.dg))

    def text(self) -> list[str]:
        lines = [
            f"Old: {self.old_file} ({len(self.old)} stations)",
            f"New: {self.new_file} ({len(self.new)} stations)",
            "",
            f"Stations in both: {len(self.common)}; missing in the new solution: {len(self.missing_in_new)}; added in "
            f"the new solution: {len(self.added_in_new)}",
        ]
        if self.common:
            dg = np.array([c.dg for c in self.common])
            low, high = int(np.argmin(dg)), int(np.argmax(dg))
            lines.append(
                f"Gravity old minus new: mean {dg.mean():.3f}, RMS {math.sqrt(np.mean(dg**2)):.3f} mGal; min "
                f"{dg[low]:.3f} at {self.common[low].station}; max {dg[high]:.3f} at {self.common[high].station}"
            )
        large = self.large
        lines.append(f"Stations with |old minus new| > {self.threshold:.3g} mGal: {len(large)}")
        lines += [f"   {c.station:<12s} {c.dg:8.3f} mGal" for c in large]
        lines.append("")
        for label, rows in (("old", self.old), ("new", self.new)):
            sigma = np.array([r.sigma for r in rows])
            lines.append(
                f"Uncertainty {label}: mean {sigma.mean():.4f}, min {sigma.min():.4f}, max {sigma.max():.4f} mGal"
            )
        if self.missing_in_new:
            lines += ["", "Missing in the new solution:", "   " + ", ".join(self.missing_in_new)]
        if self.added_in_new:
            lines += ["", "Added in the new solution:", "   " + ", ".join(self.added_in_new)]
        return lines


def compare_solutions(old_file, new_file, threshold=0.5) -> Comparison:
    """Stations are paired by name, without regard to capitals; threshold in mGal."""
    if not isinstance(threshold, (int, float)) or not threshold > 0:
        raise GravitasError("threshold", "The threshold must be a positive number in mGal.")
    result = Comparison(str(old_file), str(new_file), threshold, read_solution(old_file), read_solution(new_file))
    new = {r.station.lower(): r for r in result.new}
    old_names = {r.station.lower() for r in result.old}
    for o in result.old:
        n = new.get(o.station.lower())
        if n is None:
            result.missing_in_new.append(o.station)
        else:
            result.common.append(
                CommonStation(
                    o.station, n.lat, n.lon, o.g, n.g, o.sigma, n.sigma, o.free_air - n.free_air, o.bouguer - n.bouguer
                )
            )
    result.added_in_new = [r.station for r in result.new if r.station.lower() not in old_names]
    return result
