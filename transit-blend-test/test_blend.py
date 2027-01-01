"""Planted answers. Run: python -m unittest test_blend"""
import unittest

import numpy as np

from model import Ephemeris, fit_scene, moffat, red_noise, scene, trapezoid, twin_offset

PSF = np.array([0.1, 0.3, 0.7, 1.0])


def lopsided(shape, x, y):
    """A star image with a tail to one side, unlike the profile that is fitted to it."""
    return 0.7 * moffat(shape, x, y, PSF) + 0.3 * moffat(shape, x + 0.9, y - 0.5, PSF)


class Images(unittest.TestCase):
    xy, rel, true = np.array([[6.2, 5.7], [6.2, 5.98], [9.0, 4.0]]), np.array([1, 0.13, 0.1]), np.array([0.21, -0.13])

    def recover(self, source, seed=0, star=lambda s, x, y: moffat(s, x, y, PSF)):
        """Target at a fractional pixel, one neighbour 0.28 pixel away as in the negative control; `source` is the star that dims."""
        r, S = np.random.default_rng(seed), (13, 13)
        noise = np.full(S, 0.15)
        direct = sum(2000 * f * star(S, *(p + self.true)) for p, f in zip(self.xy, self.rel)) + 5 + r.normal(0, noise / 10)
        lost = 15 * star(S, *(self.xy[source] + self.true)) + r.normal(0, noise)
        shift, p, flux, others = fit_scene(direct, noise / 10, self.xy, self.rel, np.zeros(3, bool))
        off, cov, ratio, _ = twin_offset(direct, others, lost, noise, p, self.xy[0] + shift)
        return shift - self.true, off - (self.xy[source] - self.xy[0]), np.sqrt(np.diag(cov)), flux, ratio

    def test_shift_is_found(self):
        self.assertLess(np.abs(self.recover(0)[0]).max(), 0.01)

    def test_source_is_found_and_error_is_right(self):
        for s in (0, 1):
            z = np.array([d / e for _, d, e, _, _ in (self.recover(s, 100 * s + k) for k in range(12))])
            self.assertLess(np.abs(z.mean()), 0.8)
            # 60 trials each: 0.8 for the target, 0.35 for the neighbour. Too cautious is allowed, too confident is not.
            self.assertLess(z.std(), 1.4)

    def test_lopsided_star_makes_no_false_offset(self):
        for s, lim in ((0, 0.03), (1, 0.06)):
            d = np.mean([self.recover(s, k, lopsided)[1] for k in range(6)], 0)
            self.assertLess(np.abs(d).max(), lim)

    def test_scene_is_the_sum_of_its_stars(self):
        xy, rel = np.array([[6.2, 5.7], [3.1, 8.4]]), np.array([1, 0.3])
        one = sum(f * moffat((13, 13), x + .1, y - .2, PSF) for (x, y), f in zip(xy, rel))
        self.assertLess(np.abs(scene((13, 13), xy, rel, PSF, (.1, -.2)) - one).max(), 1e-12)

    def test_flux(self):
        _, _, _, flux, ratio = self.recover(0)
        self.assertAlmostEqual(flux / 2000, 1, delta=0.03)
        self.assertAlmostEqual(ratio / 0.0075, 1, delta=0.1)


class Times(unittest.TestCase):
    def test_prediction_error_matches_simulation(self):
        r, n, s = np.random.default_rng(1), np.array([0, 32, 79, 122, 125]), np.array([3, 2, 1, 3, 3]) / 1440
        sims = [Ephemeris(n, 100 + 23 * n + r.normal(0, s), s) for _ in range(4000)]
        for e in sims:
            e.cov = e.cov / e.inflate ** 2
        for k in (0, 79, 150):
            got = np.array([e(k)[0] for e in sims])
            self.assertAlmostEqual(got.std() / sims[0](k)[1], 1, delta=0.05)
            self.assertAlmostEqual(got.mean(), 100 + 23 * k, delta=1e-4)

    def test_dip_shape(self):
        h = np.linspace(-5, 5, 4001)
        self.assertAlmostEqual(np.trapezoid(trapezoid(h, 6, 1, 0.5), h), 5, delta=0.01)     # area = width minus ingress

    def test_red_noise(self):
        r = np.random.default_rng(2)
        w = r.normal(size=3000)
        self.assertLess(red_noise(w, 0.05), 1.25)
        self.assertGreater(red_noise(np.convolve(w, np.ones(40), "same"), 0.05), 2)

    def test_star_time_correction(self):
        """Against astropy's own light travel time from the geocentre."""
        import astropy.units as u
        from astropy.coordinates import EarthLocation, SkyCoord
        from astropy.time import Time
        from fetch import roemer
        c = SkyCoord(355.738641 * u.deg, -40.772175 * u.deg)
        geo = EarthLocation.from_geocentric(0, 0, 0, u.m)
        t = Time(2459105.2, format="jd", scale="tdb", location=geo)
        self.assertLess(abs(roemer(2105.2, 355.738641, -40.772175) - t.light_travel_time(c).to_value(u.day)) * 86400, 1.0)


if __name__ == "__main__":
    unittest.main()
