"""Closest approach on AGAMA's native adaptive integration nodes."""

from pathlib import Path

import astropy.units as u
import numpy as np
from scipy.optimize import brentq

TIME_UNIT_MYR = (u.kpc / (u.km / u.s)).to(u.Myr)
DATA = Path(__file__).parent / "data"


def load_potentials():
    try:
        import agama
    except ModuleNotFoundError as exc:
        if exc.name != "agama":
            raise
        raise ModuleNotFoundError("Install the pinned AGAMA build using the README instructions.") from exc

    units = agama.getUnits()
    expected = {"length": u.kpc, "velocity": u.km / u.s, "mass": u.Msun}
    if not units:
        agama.setUnits(length=1, velocity=1, mass=1)
    elif any(not np.isclose(units[k].to_value(v), 1, rtol=1e-12, atol=0) for k, v in expected.items()):
        raise ValueError("Use a fresh Python session or initialize AGAMA in kpc, km/s and solar masses.")

    bar = agama.Potential(str(DATA / "MWPotentialHunter24_rotating.ini"))
    axi = agama.Potential(str(DATA / "MWPotentialHunter24_axi.ini"))
    return bar, axi


def closest_approach(orbit, lookback_myr):
    """Compare both endpoints and the stationary radii inside the time window."""
    nodes = np.sort(np.fromiter(orbit, dtype=float, count=len(orbit))) * TIME_UNIT_MYR
    if not np.all(np.isfinite(nodes)) or nodes[0] > -lookback_myr + 1e-9 or nodes[-1] < -1e-9:
        raise ValueError("Orbit does not cover the requested traceback window.")

    interior = nodes[(nodes > -lookback_myr) & (nodes < 0)]
    times = np.unique(np.r_[-lookback_myr, interior, 0.0])
    states = orbit(times / TIME_UNIT_MYR)
    radial = np.einsum("ij,ij->i", states[:, :3], states[:, 3:])
    if not np.all(np.isfinite(radial)):
        raise ValueError("Orbit contains a non-finite phase-space state.")

    def radial_derivative(time_myr):
        state = orbit(time_myr / TIME_UNIT_MYR)
        return np.dot(state[:3], state[3:])

    # For a run of exact zeros, use the node nearest the present.
    zero = radial == 0.0
    zero_ends = zero & ~np.r_[zero[1:], False]
    candidates = [-lookback_myr, 0.0, *times[zero_ends]]
    bracket = ~zero[:-1] & ~zero[1:] & (np.signbit(radial[:-1]) != np.signbit(radial[1:]))
    for i in np.flatnonzero(bracket):
        candidates.append(brentq(radial_derivative, times[i], times[i + 1], xtol=1e-10, rtol=1e-12))
    candidates = np.unique(candidates)
    radii = np.linalg.norm(orbit(candidates / TIME_UNIT_MYR)[:, :3], axis=1)
    if not np.all(np.isfinite(radii)):
        raise ValueError("Non-finite distance at a closest-approach candidate.")
    index = np.argmin(radii)
    return radii[index] * 1000, candidates[index]


def trace(states, potential, lookback_myr):
    import agama

    distances = np.empty(len(states))
    times = np.empty(len(states))
    # Reduce each batch before allocating more dense orbit interpolators.
    for start in range(0, len(states), 256):
        batch = states[start:start + 256]
        orbits = agama.orbit(
            ic=batch, potential=potential, timestart=0.0,
            time=-lookback_myr / TIME_UNIT_MYR, dtype=object,
            accuracy=1e-8, verbose=False,
        )
        for index, orbit in enumerate(orbits, start):
            distances[index], times[index] = closest_approach(orbit, lookback_myr)
    return distances * u.pc, times * u.Myr
