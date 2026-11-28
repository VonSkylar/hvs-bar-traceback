# hvs-bar-traceback

How much does the Milky Way bar change a hypervelocity star's inferred closest approach to the Galactic centre? Supply the star's present-day observables, measurement uncertainties and a lookback time. The package traces the same state in the rotating Hunter et al. (2024) potential and its mass-matched axisymmetric counterpart. It reports the change in minimum three-dimensional Galactocentric distance in parsecs and compares its magnitude with the uncertainty propagated from the observations.

## Installation

Use Python 3.11 or later in an activated environment. Install the pinned AGAMA revision, then install the versioned wheel. Building AGAMA requires a C++ compiler and GSL. Its setup may prompt for optional libraries and may require platform-specific compiler and library paths. [AGAMA installation guide](https://github.com/GalacticDynamics-Oxford/Agama/blob/60d8d8b8dce4eea33e500c34700f28ebc6bbfd7b/INSTALL) · [GitHub Release v0.2.0](https://github.com/VonSkylar/hvs-bar-traceback/releases/tag/v0.2.0)

```sh
python -m pip install "numpy==2.2.6" "scipy==1.15.2" "astropy==7.0.1" setuptools wheel
python -m pip install -v --no-build-isolation "https://github.com/GalacticDynamics-Oxford/Agama/archive/60d8d8b8dce4eea33e500c34700f28ebc6bbfd7b.zip"
python -m pip install "https://github.com/VonSkylar/hvs-bar-traceback/releases/download/v0.2.0/hvs_bar_traceback-0.2.0-py3-none-any.whl"
```

Start the analysis in a fresh Python session. The first call initializes AGAMA in kpc, km/s and solar masses. These are process-wide units, so initialize them before creating other AGAMA objects in the same session.

## Compare the bar offset with measurement uncertainty

The example uses Gaia DR3 astrometry, a DESI radial velocity and the inferred distance of the observed candidate DESI-HVS1. It holds the published sky position fixed and samples the reported proper-motion and radial-velocity errors independently, with a Gaussian distance uncertainty of 0.375 kpc from half the published 16th–84th percentile interval. [Deng et al. (2026), Table 1 and §2.2](https://arxiv.org/html/2604.21646v1) · [Runnable example](examples/single_star.py)

```python
from astropy import units as u
from astropy.coordinates import SkyCoord
from hvs_bar_traceback import ObservationErrors, compare_traceback

pm = u.mas / u.yr
rv = u.km / u.s
star = SkyCoord(
    ra="16:07:59.05", dec="+33:50:35.27", unit=(u.hourangle, u.deg),
    distance=3.77 * u.kpc, pm_ra_cosdec=-18.545 * pm, pm_dec=20.904 * pm,
    radial_velocity=-145.44 * rv, frame="icrs",
)
errors = ObservationErrors(
    distance=(0.39 + 0.36) / 2 * u.kpc,
    pm_ra_cosdec=0.046 * pm, pm_dec=0.056 * pm, radial_velocity=0.81 * rv,
)
result = compare_traceback(star, lookback=30 * u.Myr, errors=errors, n_samples=1000, seed=42)
print(result.delta_r_min)
print(result.samples.observational_scale)
print(result.samples.bar_to_observational_ratio)
```

In this H24 comparison, including the rotating bar reduces the nominal closest distance by **45.76 pc**. The propagated observational scale is **72.59 pc**. The absolute bar offset is **0.63 times** the observational scale for this star, lookback window and error model.

### Input fields

| Observable | ICRS `SkyCoord` field and example unit | `ObservationErrors` field and example unit |
| --- | --- | --- |
| Right ascension | `ra`, deg | `ra_cosdec`, mas (Gaia `ra_error`) |
| Declination | `dec`, deg | `dec`, mas (Gaia `dec_error`) |
| Heliocentric distance | `distance`, kpc | `distance`, kpc |
| Proper motion in right ascension | `pm_ra_cosdec`, mas/yr (Gaia `pmra`) | `pm_ra_cosdec`, mas/yr (Gaia `pmra_error`) |
| Proper motion in declination | `pm_dec`, mas/yr (Gaia `pmdec`) | `pm_dec`, mas/yr (Gaia `pmdec_error`) |
| Heliocentric radial velocity | `radial_velocity`, km/s | `radial_velocity`, km/s |

Pass Gaussian standard deviations with units. A zero standard deviation holds a coordinate fixed. The two sky-position errors default to zero. This model samples radial velocity and distance independently of each other and of the astrometry, and truncates the Gaussian distance distribution at zero. For an independently determined distance posterior, pass its positive equal-weight distances as `distance_samples` instead of a distance standard deviation.

For Gaia astrometry, `astrometric_correlation` takes a symmetric 4×4 correlation matrix with unit diagonal. Its order is eastward position (Δα cos δ), declination, `pmra`, and `pmdec`. The upper-triangle elements, read row by row, are `ra_dec_corr`, `ra_pmra_corr`, `ra_pmdec_corr`, `dec_pmra_corr`, `dec_pmdec_corr`, and `pmra_pmdec_corr`. Omitting the matrix uses independent draws. [Gaia DR3 error conventions](https://gea.esac.esa.int/archive/documentation/GDR3/Data_processing/chap_cu3ast/sec_cu3ast_intro/ssec_cu3ast_intro_tansforms.html)

If your distance inference couples distance to proper motion, supply the equal-weight joint posterior as a one-dimensional `SkyCoord` array via `samples=draws`. Supply either `errors` or `samples`. Both paths trace each realization in both potentials, keeping the observations paired. [Example of joint inference from the parallax likelihood, Liao et al. (2023), §2](https://doi.org/10.3847/2041-8213/acb7d9)

### Reading the result

| Result | Interpretation |
| --- | --- |
| `result.bar.r_min`, `result.axisymmetric.r_min` | Nominal three-dimensional closest distance in each model, in pc |
| `result.delta_r_min`, `result.abs_delta_r_min` | Signed bar-minus-control shift and its magnitude, in pc |
| `result.samples.observational_scale` | Median absolute change in barred-model closest distance from its nominal value, in pc |
| `result.samples.bar_to_observational_ratio` | Nominal absolute bar offset divided by the observational scale. Above one, the bar offset is larger. Below one, the observational scale is larger. A zero scale yields `None`. |
| `result.samples.r_min_bar_percentiles`, `result.samples.r_min_axi_percentiles`, `result.samples.delta_percentiles` | 16th, 50th and 84th percentiles of each model's closest distance and the paired signed offset, in pc |
| `result.samples.draws` | One row per draw with both distances, times, endpoint flags and signed offset |

Set a positive lookback time appropriate to the star and the interval of interest. Each nominal solution includes the time of closest approach in signed Myr relative to the present, and `at_endpoint` flags minima at either window limit. An optional `offset_threshold` sets a distance for the `threshold_met` comparison. Calling without `errors` or `samples` computes the nominal comparison alone.

## Model and numerical method

The observer frame adopts a Sun–centre distance of 8.28 kpc, a solar height of 25 pc and a full Galactocentric solar velocity of (11.69, 240.16, 7.67) km/s in Astropy's Cartesian convention. ICRS proper motion in right ascension includes the cosine of declination. Positive radial velocity is receding. [Deng et al. (2026), §2.2](https://doi.org/10.3847/2041-8213/ae6505)

The rotating bar has a present-day angle of −0.44 rad and a pattern speed of −37.5 km/s/kpc. Both models retain the same azimuthally averaged mass distribution. The axisymmetric control keeps the multipole component and the azimuthal average of the cylindrical expansion. Integration starts at the present epoch in both potentials, with AGAMA accuracy set to `1e-8`. The solver refines sign-changing roots of **r · v** on the orbit interpolator's adaptive time grid and compares their radii, exact-node zeros and both window endpoints. [Hunter et al. (2024)](https://doi.org/10.1051/0004-6361/202450000) · [Sormani et al. (2022)](https://doi.org/10.1093/mnrasl/slac046) · [Vasiliev (2019)](https://doi.org/10.1093/mnras/sty2672)

## Attribution and citation

Yibo Yao's package code is released under the MIT License. The three INI resources are the coefficient tables and rotating wrapper used in the study, based on AGAMA's Hunter model example by Mattia Sormani, Glen Hunter and Eugene Vasiliev. The distribution includes the upstream notice and redistribution terms. Cite the software version and the scientific sources above when using its results. [Software citation](CITATION.cff) · [MIT License](LICENSE) · [AGAMA notice](AGAMA-LICENSE) · [Upstream model generator](https://github.com/GalacticDynamics-Oxford/Agama/blob/60d8d8b8dce4eea33e500c34700f28ebc6bbfd7b/py/example_mw_potential_hunter24.py)
