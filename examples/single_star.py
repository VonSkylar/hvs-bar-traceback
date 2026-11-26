"""Trace a synthetic HVS with a 1% distance uncertainty."""

import astropy.units as u
from astropy.coordinates import SkyCoord
import numpy as np

from hvs_bar_traceback import compare_traceback


def observed_star(distance):
    # Hold sky position, proper motion and radial velocity fixed as distance varies.
    fixed = np.ones(distance.shape)
    return SkyCoord(
        ra=fixed * 266.896635761546 * u.deg,
        dec=fixed * -22.931417015219242 * u.deg,
        distance=distance,
        pm_ra_cosdec=fixed * -1.977656426505598 * u.mas / u.yr,
        pm_dec=fixed * -0.9989011237520673 * u.mas / u.yr,
        radial_velocity=fixed * 684.5038546305403 * u.km / u.s,
        frame="icrs",
    )


if __name__ == "__main__":
    distance = 12.849049004705087 * u.kpc
    star = observed_star(distance)
    rng = np.random.default_rng(42)
    draws = observed_star(distance * rng.normal(1.0, 0.01, size=128))
    result = compare_traceback(star, lookback=20 * u.Myr, offset_threshold=20 * u.pc, samples=draws)
    print(f"Rotating bar      {result.bar.r_min:.2f} at {result.bar.time:.4f}")
    print(f"Axisymmetric      {result.axisymmetric.r_min:.2f} at {result.axisymmetric.time:.4f}")
    print(f"Bar minus axisymmetric       {result.delta_r_min:+.2f}")
    print(f"Absolute offset >= 20 pc     {result.threshold_met}")
    print(f"Draw percentiles (16/50/84)  {result.samples.delta_percentiles.round(2)}")
    print(f"Observational scale          {result.samples.observational_scale:.2f}")
