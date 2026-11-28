"""Draw ICRS phase-space coordinates from reported measurement errors."""

from dataclasses import dataclass

from astropy import units as u
from astropy.coordinates import SkyCoord, SphericalCosLatDifferential, SphericalRepresentation
import numpy as np
from scipy.stats import truncnorm

_PM = u.mas / u.yr
_RV = u.km / u.s


@dataclass(frozen=True, kw_only=True)
class ObservationErrors:
    """One-sigma observational errors in ICRS.

    ra_cosdec is Gaia's ra_error, a tangent-plane error in angle.
    astrometric_correlation follows (ra_cosdec, dec, pm_ra_cosdec, pm_dec).
    Supply a distance standard deviation or independent distance posterior draws.
    Distance and radial velocity are sampled independently of the astrometry.
    Use zero for a measured coordinate held fixed in the calculation.
    """

    pm_ra_cosdec: u.Quantity
    pm_dec: u.Quantity
    radial_velocity: u.Quantity
    ra_cosdec: u.Quantity = 0 * u.mas
    dec: u.Quantity = 0 * u.mas
    distance: u.Quantity | None = None
    distance_samples: u.Quantity | None = None
    astrometric_correlation: np.ndarray | None = None


def _sigma(value, unit, name):
    if not isinstance(value, u.Quantity):
        raise TypeError(f"{name} requires an Astropy quantity with units.")
    sigma = value.to_value(unit)
    if (not value.isscalar or np.any(getattr(value, "mask", False))
            or not np.isrealobj(sigma) or not np.isfinite(sigma) or sigma < 0):
        raise ValueError(f"{name} must be a finite nonnegative scalar.")
    return float(sigma)


def _distance_draws(errors, distance_kpc, rng, size):
    if (errors.distance is None) == (errors.distance_samples is None):
        raise ValueError("Supply exactly one of errors.distance and errors.distance_samples.")
    if errors.distance_samples is not None:
        samples = errors.distance_samples
        if not isinstance(samples, u.Quantity):
            raise TypeError("errors.distance_samples requires an Astropy quantity with units.")
        values = samples.to_value(u.kpc)
        if (samples.ndim != 1 or not samples.size or np.any(getattr(samples, "mask", False))
                or not np.isrealobj(values) or not np.all(np.isfinite(values) & (values > 0))):
            raise ValueError("errors.distance_samples must be a nonempty vector of finite positive distances.")
        return rng.choice(values, size=size)
    sigma = _sigma(errors.distance, u.kpc, "errors.distance")
    if sigma == 0:
        return np.full(size, distance_kpc)
    return truncnorm.rvs(
        -distance_kpc / sigma, np.inf, loc=distance_kpc, scale=sigma,
        size=size, random_state=rng,
    )


def draw_observations(star, errors, n_samples, seed):
    if not isinstance(errors, ObservationErrors):
        raise TypeError("errors must be an ObservationErrors instance.")
    if (isinstance(n_samples, (bool, np.bool_))
            or not isinstance(n_samples, (int, np.integer)) or n_samples < 1):
        raise ValueError("n_samples must be a positive integer.")

    reference = star.icrs.represent_as(SphericalRepresentation, SphericalCosLatDifferential)
    pm = reference.differentials["s"]
    distance_kpc = reference.distance.to_value(u.kpc)
    if not np.isfinite(distance_kpc) or distance_kpc <= 0:
        raise ValueError("The star must have a finite positive ICRS distance.")

    sigmas = np.array([
        _sigma(errors.ra_cosdec, u.mas, "errors.ra_cosdec"),
        _sigma(errors.dec, u.mas, "errors.dec"),
        _sigma(errors.pm_ra_cosdec, _PM, "errors.pm_ra_cosdec"),
        _sigma(errors.pm_dec, _PM, "errors.pm_dec"),
    ])
    rng = np.random.default_rng(seed)
    offsets = rng.standard_normal((n_samples, 4))
    if errors.astrometric_correlation is not None:
        matrix = np.asarray(errors.astrometric_correlation)
        if (matrix.shape != (4, 4) or not np.isrealobj(matrix)
                or not np.all(np.isfinite(matrix))
                or not np.allclose(matrix, matrix.T, atol=1e-10, rtol=0)
                or not np.allclose(np.diag(matrix), 1.0, atol=1e-10, rtol=0)):
            raise ValueError("astrometric_correlation must be a symmetric 4x4 correlation matrix.")
        eigenvalues, eigenvectors = np.linalg.eigh((matrix + matrix.T) / 2)
        if eigenvalues[0] < -1e-10:
            raise ValueError("astrometric_correlation must be positive semidefinite.")
        transform = eigenvectors * np.sqrt(np.maximum(eigenvalues, 0))
        offsets = np.einsum("ij,kj->ik", offsets, transform)
    distances = _distance_draws(errors, distance_kpc, rng, n_samples)
    rv_sigma = _sigma(errors.radial_velocity, _RV, "errors.radial_velocity")
    if not np.any(sigmas) and rv_sigma == 0 and np.all(distances == distance_kpc):
        return star.reshape(1)[np.zeros(n_samples, dtype=np.intp)]

    east, north, d_pmra, d_pmdec = (offsets * sigmas).T
    position = SkyCoord(reference.lon, reference.lat, frame="icrs")
    if np.any(sigmas[:2]):
        position = position.directional_offset_by(
            np.arctan2(east, north) * u.rad, np.hypot(east, north) * u.mas,
        )
    return SkyCoord(
        ra=position.ra, dec=position.dec, distance=distances * u.kpc,
        pm_ra_cosdec=pm.d_lon_coslat + d_pmra * _PM,
        pm_dec=pm.d_lat + d_pmdec * _PM,
        radial_velocity=pm.d_distance + rng.normal(0, rv_sigma, n_samples) * _RV,
        frame="icrs",
    )
