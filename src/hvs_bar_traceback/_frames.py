from __future__ import annotations

import astropy.coordinates as coord
import astropy.units as u


# Deng et al. (2026), ApJL, 1003, L9, Section 2.2.
# R_SUN is the full Sun-GC distance used by Astropy's galcen_distance.
R_SUN = 8.28 * u.kpc
Z_SUN = 25.0 * u.pc
ROT_V = 230.0 * u.km / u.s
SOLAR_MOTION = coord.CartesianDifferential(
    [11.69, ROT_V.to_value(u.km / u.s) + 10.16, 7.67] * u.km / u.s
)
GALCEN_FRAME = coord.Galactocentric(
    galcen_distance=R_SUN,
    z_sun=Z_SUN,
    galcen_v_sun=SOLAR_MOTION,
)
