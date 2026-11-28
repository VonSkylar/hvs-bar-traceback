"""Compare the two H24 potentials for the observed candidate DESI-HVS1.

Inputs are taken from Deng et al. (2026), Table 1 and Section 2.2.
https://doi.org/10.3847/2041-8213/ae6505
"""

import astropy.units as u
from astropy.coordinates import SkyCoord

from hvs_bar_traceback import ObservationErrors, compare_traceback


if __name__ == "__main__":
    pm_unit = u.mas / u.yr
    rv_unit = u.km / u.s
    star = SkyCoord(
        ra="16:07:59.05", dec="+33:50:35.27", unit=(u.hourangle, u.deg),
        distance=3.77 * u.kpc,
        pm_ra_cosdec=-18.545 * pm_unit, pm_dec=20.904 * pm_unit,
        radial_velocity=-145.44 * rv_unit, frame="icrs",
    )
    errors = ObservationErrors(
        # Hold the reported sky position fixed and sample the tabulated marginals.
        # Use Deng et al.'s Gaussian distance approximation, (q84 - q16) / 2.
        distance=(0.39 + 0.36) / 2 * u.kpc,
        pm_ra_cosdec=0.046 * pm_unit, pm_dec=0.056 * pm_unit,
        radial_velocity=0.81 * rv_unit,
    )
    result = compare_traceback(star, lookback=30 * u.Myr, errors=errors, n_samples=1000, seed=42)

    print(f"Rotating bar                  {result.bar.r_min:.2f} at {result.bar.time:.4f}")
    print(f"Axisymmetric                  {result.axisymmetric.r_min:.2f} at {result.axisymmetric.time:.4f}")
    print(f"Bar minus axisymmetric        {result.delta_r_min:+.2f}")
    print(f"Barred r_min (16/50/84)        {result.samples.r_min_bar_percentiles.round(2)}")
    print(f"Paired offset (16/50/84)       {result.samples.delta_percentiles.round(2)}")
    print(f"Observational scale           {result.samples.observational_scale:.2f}")
    print(f"|Bar offset| / obs. scale     {result.samples.bar_to_observational_ratio:.3f}")
