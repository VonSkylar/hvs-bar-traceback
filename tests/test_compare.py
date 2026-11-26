import unittest

from astropy import units as u
from astropy.coordinates import SkyCoord
import numpy as np

from hvs_bar_traceback import compare_traceback


def observables():
    return dict(
        ra=266.896635761546 * u.deg, dec=-22.931417015219242 * u.deg,
        distance=12.849049004705087 * u.kpc, pm_ra_cosdec=-1.977656426505598 * u.mas / u.yr,
        pm_dec=-0.9989011237520673 * u.mas / u.yr, radial_velocity=684.5038546305403 * u.km / u.s,
    )


class TestCompare(unittest.TestCase):
    def setUp(self):
        self.star = SkyCoord(**observables())
        self.window = 20 * u.Myr

    def test_reference_tracebacks(self):
        # Reference values from the research solver for GC state (4.5, 1.2, 0.6, 700, 190, 110).
        result = compare_traceback(self.star, lookback=self.window)
        np.testing.assert_allclose([result.bar.r_min.to_value(u.pc), result.axisymmetric.r_min.to_value(u.pc)],
                                   [149.70029276, 143.53292141], atol=1e-4, rtol=0)
        np.testing.assert_allclose([result.bar.time.to_value(u.Myr), result.axisymmetric.time.to_value(u.Myr)],
                                   [-5.88061276, -5.88226584], atol=1e-6, rtol=0)
        self.assertAlmostEqual(result.delta_r_min.to_value(u.pc), 6.16737135, places=4)
        self.assertFalse(result.bar.at_endpoint)
        self.assertFalse(result.axisymmetric.at_endpoint)
        self.assertIsNone(result.threshold_met)
        self.assertIsNone(result.samples)

    def test_inclusive_threshold(self):
        offset = compare_traceback(self.star, lookback=self.window).abs_delta_r_min
        result = compare_traceback(self.star, lookback=self.window, offset_threshold=offset)
        self.assertIs(result.threshold_met, True)
        result = compare_traceback(self.star, lookback=self.window, offset_threshold=0.02*u.kpc)
        self.assertIs(result.threshold_met, False)

    def test_negative_signed_offset(self):
        values = observables()
        values["pm_ra_cosdec"] = -3 * u.mas / u.yr
        result = compare_traceback(SkyCoord(**values), lookback=self.window, offset_threshold=10*u.pc)
        self.assertAlmostEqual(result.delta_r_min.to_value(u.pc), -16.59581556, places=4)
        self.assertEqual(result.abs_delta_r_min, -result.delta_r_min)
        self.assertTrue(result.threshold_met)

    def test_paired_draws(self):
        values = {name: np.repeat(value, 3) for name, value in observables().items()}
        values["distance"] *= np.array([1.05, 0.98, 1.0])
        draws = SkyCoord(**values)
        result = compare_traceback(self.star, lookback=self.window, samples=draws)
        individual = [compare_traceback(row, lookback=self.window) for row in draws]
        offsets = [r.delta_r_min.to_value(u.pc) for r in individual]
        bar_distances = [r.bar.r_min.to_value(u.pc) for r in individual]
        np.testing.assert_allclose(result.samples.draws["delta_r_min"].to_value(u.pc), offsets, atol=1e-6)
        np.testing.assert_allclose(result.samples.delta_percentiles.to_value(u.pc), np.percentile(offsets, [16, 50, 84]), atol=1e-6)
        scale = np.median(np.abs(np.array(bar_distances) - result.bar.r_min.to_value(u.pc)))
        self.assertAlmostEqual(result.samples.observational_scale.to_value(u.pc), scale, places=6)

    def test_window_endpoints(self):
        result = compare_traceback(self.star, lookback=1*u.Myr)
        self.assertTrue(result.bar.at_endpoint and result.axisymmetric.at_endpoint)
        self.assertAlmostEqual(result.bar.time.to_value(u.Myr), -1)
        # Reverse the present Galactocentric velocity to make today the closest endpoint.
        from hvs_bar_traceback._frames import GALCEN_FRAME
        gc = self.star.transform_to(GALCEN_FRAME)
        data = gc.cartesian.with_differentials(-gc.velocity)
        inward = SkyCoord(GALCEN_FRAME.realize_frame(data))
        result = compare_traceback(inward, lookback=1*u.Myr)
        self.assertTrue(result.bar.at_endpoint and result.axisymmetric.at_endpoint)
        self.assertEqual(result.bar.time.to_value(u.Myr), 0)

    def test_bad_window_threshold_draws_and_state(self):
        for args in (dict(lookback=0*u.Myr), dict(lookback=20), dict(lookback=1*u.pc),
                     dict(lookback=self.window, offset_threshold=-1*u.pc),
                     dict(lookback=self.window, samples=self.star)):
            with self.subTest(args=args), self.assertRaises((TypeError, ValueError)):
                compare_traceback(self.star, **args)
        for missing in (("radial_velocity",), ("distance",), ("pm_ra_cosdec", "pm_dec")):
            values = observables()
            for name in missing:
                del values[name]
            incomplete = SkyCoord(**values)
            with self.subTest(missing=missing), self.assertRaises(ValueError):
                compare_traceback(incomplete, lookback=self.window)
        with self.assertRaises(ValueError):
            compare_traceback(SkyCoord(**(observables() | {"distance": np.nan*u.kpc})), lookback=self.window)
