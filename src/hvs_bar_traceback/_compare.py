"""Compare the same measured state in the matched Hunter et al. potentials."""

from dataclasses import dataclass

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import QTable
import numpy as np

from ._frames import GALCEN_FRAME
from ._orbits import load_potentials, trace
from ._uncertainties import ObservationErrors, draw_observations


@dataclass(frozen=True)
class ClosestApproach:
    r_min: u.Quantity
    time: u.Quantity
    at_endpoint: bool


@dataclass(frozen=True)
class SampleComparison:
    draws: QTable
    delta_percentiles: u.Quantity
    observational_scale: u.Quantity
    r_min_bar_percentiles: u.Quantity
    r_min_axi_percentiles: u.Quantity
    bar_to_observational_ratio: float | None


@dataclass(frozen=True)
class TracebackComparison:
    bar: ClosestApproach
    axisymmetric: ClosestApproach
    delta_r_min: u.Quantity
    abs_delta_r_min: u.Quantity
    threshold_met: bool | None
    samples: SampleComparison | None


def _states(coord, *, nominal):
    if not isinstance(coord, SkyCoord):
        raise TypeError("Pass the star and its observational samples as Astropy SkyCoord objects.")
    if nominal and not coord.isscalar:
        raise ValueError("star must be one scalar SkyCoord.")
    if not nominal and (coord.ndim != 1 or not coord.size):
        raise ValueError("samples must be a nonempty one-dimensional SkyCoord array.")
    if np.any(coord.mask):
        raise ValueError("Sky coordinates must be unmasked.")
    differential = coord.data.differentials.get("s")
    if differential is None or len(differential.components) != 3:
        raise ValueError("Supply both proper motions and a radial velocity, or a full Cartesian velocity.")
    if not coord.cartesian.xyz.unit.is_equivalent(u.kpc):
        raise ValueError("A physical distance is required.")
    distance = getattr(coord.data, "distance", None)
    if distance is not None and np.any(distance <= 0 * u.kpc):
        raise ValueError("Spherical distances must be positive.")
    gc = coord.transform_to(GALCEN_FRAME)
    pos = gc.cartesian.xyz.to_value(u.kpc)
    vel = gc.velocity.d_xyz.to_value(u.km / u.s)
    states = np.atleast_2d(np.concatenate((pos, vel), axis=0).T)
    if not np.all(np.isfinite(states)):
        raise ValueError("Phase-space coordinates must be finite.")
    return states


def _scalar(value, unit, name):
    if not isinstance(value, u.Quantity):
        raise TypeError(f"{name} requires an Astropy quantity with units.")
    if not value.isscalar or not np.isfinite(value.value):
        raise ValueError(f"{name} must be a finite scalar.")
    return float(value.to_value(unit))


def _endpoints(times, duration):
    # The start can differ by one round-trip conversion between AGAMA time and Myr.
    return (times.value == 0.0) | (np.abs(times.value + duration) <= 4 * np.spacing(duration))


def compare_traceback(
    star: SkyCoord,
    *,
    lookback: u.Quantity,
    offset_threshold: u.Quantity | None = None,
    samples: SkyCoord | None = None,
    errors: ObservationErrors | None = None,
    n_samples: int = 1000,
    seed: int | None = None,
) -> TracebackComparison:
    """Trace one nominal SkyCoord and optional paired draws from today to -lookback.

    lookback is a positive time quantity. offset_threshold is a nonnegative length.
    Use errors to generate n_samples draws, optionally with a reproducible
    seed, or supply a 1-D SkyCoord of equal-weight joint draws via samples.
    Distances are returned in pc and signed times in Myr relative to the present.
    Sample percentiles [16, 50, 84] refer to signed bar-minus-axisymmetric offsets.
    """
    duration = _scalar(lookback, u.Myr, "lookback")
    if duration <= 0:
        raise ValueError("lookback must be positive.")
    threshold = None
    if offset_threshold is not None:
        threshold = _scalar(offset_threshold, u.pc, "offset_threshold")
        if threshold < 0:
            raise ValueError("offset_threshold must be nonnegative.")

    states = _states(star, nominal=True)
    if errors is not None:
        if samples is not None:
            raise ValueError("Supply either errors or samples.")
        samples = draw_observations(star, errors, n_samples, seed)
    if samples is not None:
        states = np.vstack((states, _states(samples, nominal=False)))
    bar, axi = load_potentials()
    rb, tb = trace(states, bar, duration)
    ra, ta = trace(states, axi, duration)
    eb, ea = _endpoints(tb, duration), _endpoints(ta, duration)
    delta = rb - ra
    offset = abs(delta[0])

    summary = None
    if samples is not None:
        rows = QTable({
            "r_min_bar": rb[1:], "r_min_axi": ra[1:], "delta_r_min": delta[1:],
            "time_bar": tb[1:], "time_axi": ta[1:],
            "endpoint_bar": eb[1:], "endpoint_axi": ea[1:],
        })
        observational_scale = np.median(abs(rb[1:] - rb[0]))
        summary = SampleComparison(
            draws=rows,
            delta_percentiles=np.percentile(delta[1:], [16, 50, 84]),
            observational_scale=observational_scale,
            r_min_bar_percentiles=np.percentile(rb[1:], [16, 50, 84]),
            r_min_axi_percentiles=np.percentile(ra[1:], [16, 50, 84]),
            bar_to_observational_ratio=float(offset / observational_scale) if observational_scale.value > 0 else None,
        )
    return TracebackComparison(
        bar=ClosestApproach(rb[0], tb[0], bool(eb[0])),
        axisymmetric=ClosestApproach(ra[0], ta[0], bool(ea[0])),
        delta_r_min=delta[0],
        abs_delta_r_min=offset,
        threshold_met=None if threshold is None else bool(offset.to_value(u.pc) >= threshold),
        samples=summary,
    )
