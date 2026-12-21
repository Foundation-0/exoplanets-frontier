"""Planted eccentric orbits, seen at either eclipse, come back with honest errors. Run: python -m unittest test_secondary"""
import unittest
import numpy as np
import secondary, test_orbit


class Kepler(unittest.TestCase):
    def test_pulls(self):
        rng, z = np.random.default_rng(5), []
        P, T0 = 3.1234567, 2458500.3               # the ephemeris inside test_orbit.star
        for i in range(60):
            ec, om, sign = rng.uniform(.1, .5), rng.uniform(0, 2 * np.pi), 1 if i % 2 else -1
            t, v, e = test_orbit.star(rng, K=30, ecc=ec, om=om, err=1.0)
            q = np.sqrt((1 - ec) / (1 + ec))
            E = lambda u: 2 * np.arctan2(q * np.sin((u - om) / 2), np.cos((u - om) / 2))
            M = lambda u: E(u) - ec * np.sin(E(u))
            T = T0 if sign > 0 else T0 + P * (M(-np.pi / 2) - M(np.pi / 2)) / (2 * np.pi)   # time of the other conjunction
            k = secondary.kfit(t, v, e, P, T, sign)
            z.append(((k["esinw"] - ec * np.sin(om)) / k["s_esinw"], (k["ecosw"] - ec * np.cos(om)) / k["s_ecosw"], (k["Kkep"] - 30) / k["sKkep"]))
        z = np.array(z)
        self.assertTrue(np.all(abs(z.mean(0)) < 0.4), z.mean(0))
        self.assertTrue(np.all((z.std(0) > 0.7) & (z.std(0) < 1.3)), z.std(0))


if __name__ == "__main__":
    unittest.main()
