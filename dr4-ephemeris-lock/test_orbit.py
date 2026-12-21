"""Synthetic checks: planted orbits come back, the sign convention is right, noise gives no detections."""
import unittest
import numpy as np
import orbit


def star(rng, n=40, K=0.0, P=3.1234567, T0=2458500.3, err=1.5, ecc=0.0, om=0.0):
    t = np.sort(rng.uniform(1690, 3670, n)) + orbit.GAIA_T0
    e = err * rng.uniform(0.7, 1.4, n)
    # full Kepler model: star's velocity, companion transiting at T0
    nu_tr = np.pi / 2 - om                       # om = argument of periastron of the star
    E_tr = 2 * np.arctan(np.sqrt((1 - ecc) / (1 + ecc)) * np.tan(nu_tr / 2))
    M = 2 * np.pi * (t - T0) / P + E_tr - ecc * np.sin(E_tr)
    E = M.copy()
    for _ in range(60):
        E = E - (E - ecc * np.sin(E) - M) / (1 - ecc * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
    v = 12.0 + K * (np.cos(nu + om) + ecc * np.cos(om)) + rng.normal(0, e)
    return t, v, e


class T(unittest.TestCase):
    P, T0 = 3.1234567, 2458500.3

    def test_kepler_sign_and_size(self):
        rng = np.random.default_rng(1)
        z = [orbit.fit(*star(rng, K=10.0), self.P, self.T0) for _ in range(200)]
        self.assertAlmostEqual(np.mean([f["K"] for f in z]), 10.0, delta=0.1)
        self.assertAlmostEqual(np.std([(f["K"] - 10) / f["sK"] for f in z]), 1.0, delta=0.2)

    def test_eccentric_orbit_keeps_sign(self):
        rng = np.random.default_rng(2)
        for om in np.linspace(0, 2 * np.pi, 9):
            f = orbit.fit(*star(rng, K=20.0, ecc=0.2, om=om, err=0.5), self.P, self.T0)
            self.assertGreater(f["K"], 15)
            self.assertLess(abs(f["C"]), 0.5 * f["K"])

    def test_noise_gives_no_detection(self):
        rng = np.random.default_rng(3)
        S = []
        for _ in range(3000):
            t, v, e = star(rng)
            f, sg = orbit.detection(t, v, e, self.P, self.T0, rng)
            self.assertEqual(sg, 0)
            S.append(f["S"])
        self.assertAlmostEqual(np.std(S), 1.0, delta=0.08)

    def test_wrong_phase_is_rejected(self):
        rng = np.random.default_rng(4)
        t, v, e = star(rng, K=30.0)
        self.assertEqual(orbit.detection(t, v, e, self.P, self.T0, rng)[1], 1)
        self.assertEqual(orbit.detection(t, v, e, self.P, self.T0 + self.P / 2, rng)[1], -1)
        self.assertEqual(orbit.detection(t, v, e, self.P, self.T0 + self.P / 4, rng)[1], 0)

    def test_mass_against_jupiter(self):
        # Jupiter on the Sun: 12.5 m/s at 4332.6 d. A 0.1 Msun star at 11.62 d on 1.4 Msun: a few km/s.
        self.assertAlmostEqual(orbit.mass(0.01247, 4332.6, 1.0) / orbit.MJ, 1.0, delta=0.01)
        k = orbit.KMS_SUN * 11.62 ** (-1 / 3) * 0.1 / 1.5 ** (2 / 3)
        self.assertAlmostEqual(orbit.mass(k, 11.62, 1.4), 0.1, places=6)


if __name__ == "__main__":
    unittest.main()
