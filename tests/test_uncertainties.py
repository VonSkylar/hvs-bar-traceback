from dataclasses import replace
import unittest

from astropy import units as u
from astropy.coordinates import SkyCoord
import numpy as np

from hvs_bar_traceback import ObservationErrors, compare_traceback
from hvs_bar_traceback._uncertainties import draw_observations


class TestObservationErrors(unittest.TestCase):
    def setUp(self):
        self.star = SkyCoord(
            ra=266.89663576 * u.deg, dec=-22.93141702 * u.deg,
            distance=12.849049 * u.kpc,
            pm_ra_cosdec=-1.97765643 * u.mas / u.yr, pm_dec=-0.99890112 * u.mas / u.yr,
            radial_velocity=684.503855 * u.km / u.s,
        )
        self.errors = ObservationErrors(
            ra_cosdec=1 * u.mas, dec=2 * u.mas,
            pm_ra_cosdec=0.2 * u.mas / u.yr, pm_dec=0.3 * u.mas / u.yr,
            distance=1 * u.kpc, radial_velocity=3 * u.km / u.s,
        )

    def test_joint_gaia_offsets_and_units(self):
        correlation = np.eye(4)
        correlation[0, 2] = correlation[2, 0] = 0.7
        correlation[2, 3] = correlation[3, 2] = -0.5
        errors = replace(self.errors, astrometric_correlation=correlation)
        draws = draw_observations(self.star, errors, 7000, 42)
        # Gaia alpha-star errors describe the eastward angular offset, not delta RA.
        centre = SkyCoord(self.star.ra, self.star.dec)
        east, north = centre.spherical_offsets_to(SkyCoord(draws.ra, draws.dec))
        data = np.array([
            east.to_value(u.mas), north.to_value(u.mas),
            draws.pm_ra_cosdec.to_value(u.mas / u.yr), draws.pm_dec.to_value(u.mas / u.yr),
            draws.distance.to_value(u.kpc), draws.radial_velocity.to_value(u.km / u.s),
        ])
        np.testing.assert_allclose(np.std(data, axis=1), [1, 2, 0.2, 0.3, 1, 3], rtol=0.04)
        np.testing.assert_allclose(np.corrcoef(data[:4]), correlation, atol=0.04)

    def test_errors_produce_the_same_results_as_explicit_draws(self):
        draws = draw_observations(self.star, self.errors, 72, 42)
        kwargs = dict(lookback=20 * u.Myr)
        expected = compare_traceback(self.star, samples=draws, **kwargs)
        actual = compare_traceback(self.star, errors=self.errors, n_samples=72, seed=42, **kwargs)
        np.testing.assert_array_equal(actual.samples.draws["delta_r_min"], expected.samples.draws["delta_r_min"])
        for label in ("bar", "axi"):
            column = actual.samples.draws[f"r_min_{label}"]
            np.testing.assert_array_equal(
                getattr(actual.samples, f"r_min_{label}_percentiles"),
                np.percentile(column, [16, 50, 84]),
            )
        self.assertAlmostEqual(actual.samples.bar_to_observational_ratio,
                               (actual.abs_delta_r_min / actual.samples.observational_scale).value)

    def test_positive_distance_sampling_and_empirical_distances(self):
        wide = replace(self.errors, distance=20 * u.kpc)
        draws = draw_observations(self.star, wide, 100, 42)
        self.assertTrue(np.all(draws.distance > 0 * u.kpc))
        posterior = [8000, 12500, 13500] * u.pc
        errors = replace(self.errors, distance=None, distance_samples=posterior)
        draws = draw_observations(self.star, errors, 100, 42)
        np.testing.assert_array_equal(np.unique(draws.distance), posterior.to(u.kpc))

    def test_fixed_coordinates_have_zero_uncertainty_scale(self):
        errors = ObservationErrors(
            pm_ra_cosdec=0 * u.mas / u.yr, pm_dec=0 * u.mas / u.yr,
            distance=0 * u.kpc, radial_velocity=0 * u.km / u.s,
        )
        result = compare_traceback(self.star, lookback=20 * u.Myr, errors=errors, n_samples=8)
        self.assertEqual(result.samples.observational_scale, 0 * u.pc)
        self.assertIsNone(result.samples.bar_to_observational_ratio)

    def test_malformed_measurement_errors(self):
        with self.assertRaisesRegex(ValueError, "either errors or samples"):
            compare_traceback(self.star, lookback=20 * u.Myr, errors=self.errors, samples=self.star)
        for error in (
            {"distance": -1 * u.kpc},
            {"distance_samples": [9, 10] * u.kpc},
            {"distance": None, "distance_samples": [10, -10] * u.kpc},
            {"astrometric_correlation": np.eye(5)},
            {"astrometric_correlation": np.full((4, 4), 2.0) - np.eye(4)},
        ):
            with self.subTest(error=error), self.assertRaises(ValueError):
                draw_observations(self.star, replace(self.errors, **error), 100, 42)
        with self.assertRaisesRegex(ValueError, "n_samples"):
            draw_observations(self.star, self.errors, 0, 42)
