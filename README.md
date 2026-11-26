# hvs-bar-traceback

How much does the Milky Way bar change a hypervelocity star's inferred closest approach to the Galactic centre? Supply the star's present-day position and velocity and a lookback time. The package traces the same state in the rotating Hunter et al. (2024) potential and its mass-matched axisymmetric counterpart. It returns the minimum three-dimensional Galactocentric distance in each model and their signed difference in parsecs.

## Installation

Use Python 3.11 or later and install AGAMA separately. The reference build uses Python 3.11, NumPy 2.2.6, SciPy 1.15.2 and Astropy 7.0.1. Building AGAMA requires a C++ compiler and GSL. In an activated Python environment, install the dependencies, build the fixed AGAMA revision, and install the release wheel. Follow AGAMA's platform-specific instructions for compiler and library paths. [AGAMA installation guide](https://github.com/GalacticDynamics-Oxford/Agama/blob/60d8d8b8dce4eea33e500c34700f28ebc6bbfd7b/INSTALL)

```sh
python -m pip install "numpy==2.2.6" "scipy==1.15.2" "astropy==7.0.1" setuptools wheel
python -m pip install -v --no-build-isolation "https://github.com/GalacticDynamics-Oxford/Agama/archive/60d8d8b8dce4eea33e500c34700f28ebc6bbfd7b.zip"
python -m pip install "https://github.com/VonSkylar/hvs-bar-traceback/releases/download/v0.1.0/hvs_bar_traceback-0.1.0-py3-none-any.whl"
```

AGAMA can prompt for optional libraries during compilation. Orbit integration requires GSL. Start the analysis in a fresh Python session. The first call initializes AGAMA in kpc, km/s and solar masses. These are process-wide units, so initialize them before creating other AGAMA objects in the same session.

## One star

```python
from astropy import units as u
from astropy.coordinates import SkyCoord
from hvs_bar_traceback import compare_traceback

star = SkyCoord(
    ra=266.89663576 * u.deg, dec=-22.93141702 * u.deg,
    distance=12.849049 * u.kpc,
    pm_ra_cosdec=-1.97765643 * u.mas / u.yr, pm_dec=-0.99890112 * u.mas / u.yr,
    radial_velocity=684.503855 * u.km / u.s, frame="icrs",
)
result = compare_traceback(star, lookback=20 * u.Myr, offset_threshold=20 * u.pc)
print(result.bar.r_min, result.axisymmetric.r_min, result.delta_r_min)
```

For this synthetic star the closest distances are 149.70 pc and 143.53 pc. Including the rotating bar increases the minimum distance by 6.17 pc. The absolute offset is below the illustrative 20 pc threshold.

Choose a positive lookback time appropriate to the star's lifetime or the interval of interest. Each model returns `r_min`, the signed `time` of closest approach in Myr relative to the present, and `at_endpoint`. An endpoint minimum describes the best approach within the supplied window. `delta_r_min` is the rotating-bar value minus the axisymmetric value. `abs_delta_r_min` is its magnitude. For a supplied nonnegative `offset_threshold`, `threshold_met` tests whether the magnitude reaches or exceeds that threshold.

## Observational uncertainty

Supply an equal-weight, one-dimensional array of six-dimensional `SkyCoord` draws for the same star via `samples=draws`. Each draw goes into both potentials. Use jointly sampled distances, proper motions and radial velocities when the underlying measurements or distance inference are correlated. The runnable example draws a 1% Gaussian distance error at fixed sky position, proper motions and radial velocity. Each distance draw changes both the position and transverse velocity. [Example script](examples/single_star.py)

| Result | Interpretation |
| --- | --- |
| `result.samples.draws` | One row per input draw in the original order, with both distances, times, endpoint flags and signed offset |
| `result.samples.delta_percentiles` | 16th, 50th and 84th percentiles of the paired signed offsets, in pc |
| `result.samples.observational_scale` | Median absolute change in barred-model closest distance from its nominal value, in pc |

Compare `result.abs_delta_r_min` with `result.samples.observational_scale` to assess the bar-induced shift relative to the supplied measurement uncertainties. In the example's 128 seeded draws the paired offset percentiles are 3.62, 6.21 and 7.93 pc. The observational scale is 10.86 pc, larger than this star's nominal 6.17 pc bar-induced shift over 20 Myr.

## Model and numerical method

The observer frame adopts a Sun–centre distance of 8.28 kpc, a solar height of 25 pc and a full Galactocentric solar velocity of (11.69, 240.16, 7.67) km/s in Astropy's Cartesian convention. ICRS proper motion in right ascension includes the cosine of declination. Positive radial velocity is receding. [Deng et al. (2026), §2.2](https://doi.org/10.3847/2041-8213/ae6505)

The rotating bar has a present-day angle of −0.44 rad and a pattern speed of −37.5 km/s/kpc. Both models retain the same azimuthally averaged mass distribution. The axisymmetric control keeps the multipole component and the azimuthal average of the cylindrical expansion. Integration starts at the present epoch in both potentials, with AGAMA accuracy set to `1e-8`. The solver refines sign-changing roots of **r · v** on the orbit interpolator's adaptive time grid and compares their radii, exact-node zeros and both window endpoints. [Hunter et al. (2024)](https://doi.org/10.1051/0004-6361/202450000) · [Sormani et al. (2022)](https://doi.org/10.1093/mnrasl/slac046) · [Vasiliev (2019)](https://doi.org/10.1093/mnras/sty2672)

## Attribution and citation

Yibo Yao's package code is released under the MIT License. The three INI resources are the coefficient tables and rotating wrapper used in the study, based on AGAMA's Hunter model example by Mattia Sormani, Glen Hunter and Eugene Vasiliev. The distribution includes the upstream notice and redistribution terms. Cite the software version and the scientific sources above when using its results. [Software citation](CITATION.cff) · [MIT License](LICENSE) · [AGAMA notice](AGAMA-LICENSE) · [Upstream model generator](https://github.com/GalacticDynamics-Oxford/Agama/blob/60d8d8b8dce4eea33e500c34700f28ebc6bbfd7b/py/example_mw_potential_hunter24.py)
