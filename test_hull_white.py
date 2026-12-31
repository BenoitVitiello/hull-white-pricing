"""Numerical checks and end-to-end comparisons with the C# implementation."""

import csv
from math import exp, log, pi, sqrt
from pathlib import Path
import shutil
from statistics import NormalDist
import subprocess
import sys
import unittest

from hull_white import PayerSwaption, calibrate, loading, swap


def curve(t):
    return exp(-0.03 * t)


class PricingTests(unittest.TestCase):
    def test_zero_mean_reversion_limit(self):
        self.assertEqual(loading(0, 5), 5)
        self.assertAlmostEqual(loading(1e-12, 5), 5, places=9)

    def test_zero_volatility_is_discounted_intrinsic_value(self):
        rate, annuity = swap(curve, 2, 5)
        for strike in (rate - .01, rate, rate + .01):
            option = PayerSwaption(curve, 2, 5, strike, .08, 0)
            self.assertAlmostEqual(option.price(), annuity * max(rate - strike, 0), places=13)

    def test_one_payment_equals_a_scaled_zero_coupon_bond_put(self):
        # A one-year underlying swap has just one terminal payment.
        expiry, strike, a, sigma = 3, .035, .08, .01
        bond_strike = 1 / (1 + strike)
        vol = sigma * sqrt((1 - exp(-2 * a * expiry)) / (2 * a)) * (1 - exp(-a)) / a
        d1 = log(curve(expiry + 1) / (bond_strike * curve(expiry))) / vol + vol / 2
        cdf = NormalDist().cdf
        put = bond_strike * curve(expiry) * cdf(vol - d1) - curve(expiry + 1) * cdf(-d1)
        option = PayerSwaption(curve, expiry, 1, strike, a, sigma)
        self.assertAlmostEqual(option.price(), (1 + strike) * put, places=12)

    def test_strike_and_volatility_ordering(self):
        def price(k, sigma):
            return PayerSwaption(curve, 2, 5, k, .1, sigma).price()

        self.assertLess(price(.04, .01), price(.03, .01))
        self.assertGreater(price(.03, .02), price(.03, .01))

    def test_known_parameter_recovery(self):
        quotes = []
        for expiry, tenor in [(1, 2), (1, 10), (3, 5), (5, 5), (10, 5)]:
            k, annuity = swap(curve, expiry, tenor)
            premium = PayerSwaption(curve, expiry, tenor, k, .08, .01).price()
            quotes.append((expiry, tenor, premium * 10_000 / (annuity * sqrt(expiry / (2 * pi)))))
        a, sigma, rmse = calibrate(curve, quotes)
        self.assertAlmostEqual(a, .08, delta=1e-5)
        self.assertAlmostEqual(sigma, .01, delta=1e-6)
        self.assertLess(rmse, .001)

    def test_invalid_inputs(self):
        for tenor, sigma in [(0, .01), (2, -.01), (2, float("nan"))]:
            with self.assertRaises(ValueError):
                PayerSwaption(curve, 2, tenor, .03, .08, sigma)
        for value in (0, -1, float("nan"), float("inf")):
            with self.subTest(discount=value), self.assertRaises(ValueError):
                PayerSwaption(lambda t: value if t == 4 else curve(t), 2, 5, .03, .08, .01)
        for quotes in ([], [(0, 5, 65)], [(1, 0, 65)], [(1, 5, -2)], [(1, 5, float("nan"))]):
            with self.subTest(quotes=quotes), self.assertRaises(ValueError):
                calibrate(curve, quotes)
        with self.assertRaises(ValueError):
            PayerSwaption(curve, 2, 5, .03, .08, .01).monte_carlo(paths=1)


def run(*args):
    return subprocess.check_output(args, cwd=Path(__file__).parent, text=True, timeout=120).splitlines()


def scenarios(lines):
    rows = csv.DictReader(lines)
    return {int(r["shock_bp"]): (float(r["unhedged_pnl"]), float(r["hedged_pnl"])) for r in rows}


class ExampleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.demo = run(sys.executable, "hull_white.py")
        cls.sweep = scenarios(run(sys.executable, "hull_white.py", "--sweep"))

    def test_demo_and_monte_carlo(self):
        # Both CLIs exit unsuccessfully outside four standard errors.
        self.assertEqual(self.demo[0], "Calibration: a=0.0715, sigma=0.007638, RMSE=0.92 bp/sqrt(year)")
        self.assertEqual(self.demo[1], "2Y x 5Y payer price: 15579.10")
        self.assertTrue(self.demo[3].startswith("Monte Carlo: "))

    def test_hedge_cancels_the_central_difference(self):
        self.assertEqual(list(self.sweep), [-50, -10, -1, 0, 1, 10, 50])
        self.assertEqual(self.sweep[0], (0, 0))
        self.assertAlmostEqual(self.sweep[-1][1], self.sweep[1][1], delta=2e-6)
        self.assertAlmostEqual(self.sweep[10][1], 107.11, delta=.005)
        for bp in (-50, -10, -1, 1, 10, 50):
            raw, hedged = self.sweep[bp]
            self.assertGreater(raw * bp, 0)
            self.assertLess(abs(hedged), abs(raw))

    @unittest.skipUnless(shutil.which("dotnet"), "install the .NET SDK for cross-language checks")
    def test_csharp_parity(self):
        command = ("dotnet", "run", "--project", "HullWhite.csproj")
        demo = run(*command)
        self.assertEqual(demo[-4:-1], self.demo[:3])
        self.assertTrue(demo[-1].startswith("Monte Carlo: "))
        rows = scenarios(run(*command, "--no-build", "--", "--sweep"))
        self.assertEqual(rows.keys(), self.sweep.keys())
        for bp, row in self.sweep.items():
            for cs, py in zip(rows[bp], row):
                self.assertAlmostEqual(cs, py, delta=2e-6)


if __name__ == "__main__":
    unittest.main()
