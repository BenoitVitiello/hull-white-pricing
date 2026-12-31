from argparse import ArgumentParser
from math import erfc, exp, expm1, isfinite, pi, sqrt
from random import Random
from statistics import fmean, stdev


def loading(a, years):
    return -expm1(-a * years) / a if a else years


def discount_factor(curve, t):
    value = curve(t)
    if not isfinite(value) or value <= 0:
        raise ValueError(f"expected a finite positive discount factor at t={t}")
    return value


class PayerSwaption:
    def __init__(self, discount, expiry, tenor, strike, a, sigma):
        if type(tenor) is not int or tenor < 1:
            raise ValueError("tenor must be a positive number of annual payments")
        if not all(map(isfinite, (expiry, strike, a, sigma))) or min(expiry, a, sigma) < 0:
            raise ValueError("expected finite inputs and nonnegative expiry, a and sigma")
        self.discount = discount_factor(discount, expiry)
        scale = sigma * sqrt(loading(2 * a, expiry))
        self.cashflows = [
            ((strike + (year == tenor)) * discount_factor(discount, expiry + year) / self.discount,
             scale * loading(a, year))
            for year in range(1, tenor + 1)
        ]

    def payoff(self, z):
        coupon_bond = sum(weight * exp(-vol * (z + vol / 2))
                          for weight, vol in self.cashflows)
        return max(1 - coupon_bond, 0)

    def price(self):
        final_weight, final_vol = self.cashflows[-1]
        if final_vol == 0:
            return self.discount * self.payoff(0)
        if final_weight <= 0:
            return self.discount * (1 - sum(weight for weight, _ in self.cashflows))

        low, high = -12., 12.
        for _ in range(40):
            middle = (low + high) / 2
            if self.payoff(middle) > 0:
                high = middle
            else:
                low = middle
        threshold = (low + high) / 2
        exercise = erfc(threshold / sqrt(2))
        coupons = sum(weight * erfc((threshold + vol) / sqrt(2))
                      for weight, vol in self.cashflows)
        return self.discount * max(exercise - coupons, 0) / 2

    def monte_carlo(self, paths=50_000):
        if paths < 2:
            raise ValueError("at least two paths are required to estimate standard error")
        rng = Random(42)
        samples = [self.discount * self.payoff(rng.gauss(0, 1)) for _ in range(paths)]
        return fmean(samples), stdev(samples) / sqrt(paths)


def swap(discount, expiry, tenor):
    if type(tenor) is not int or tenor < 1 or not isfinite(expiry) or expiry < 0:
        raise ValueError("expected a nonnegative expiry and a positive integer tenor")
    payments = [discount_factor(discount, expiry + year) for year in range(1, tenor + 1)]
    annuity = sum(payments)
    floating = discount_factor(discount, expiry) - payments[-1]
    return floating / annuity, annuity


def minimize(objective, low, high):
    for _ in range(32):
        left, right = (2 * low + high) / 3, (low + 2 * high) / 3
        if objective(left) < objective(right):
            high = right
        else:
            low = left
    return (low + high) / 2


def calibrate(discount, quotes):
    instruments = []
    for expiry, tenor, vol_bps in quotes:
        if expiry <= 0 or not isfinite(vol_bps) or vol_bps < 0:
            raise ValueError("calibration requires a positive expiry and finite nonnegative volatility")
        strike, annuity = swap(discount, expiry, tenor)
        price_to_bps = 10_000 / (annuity * sqrt(expiry / (2 * pi)))
        instruments.append((expiry, tenor, strike, vol_bps, price_to_bps))
    if not instruments:
        raise ValueError("at least one calibration quote is required")

    def mse(a, sigma):
        errors = [(PayerSwaption(discount, expiry, tenor, strike, a, sigma).price()
                   * price_to_bps - vol_bps) ** 2
                  for expiry, tenor, strike, vol_bps, price_to_bps in instruments]
        return fmean(errors)

    def fit_volatility(a):
        sigma = minimize(lambda s: mse(a, s), .0001, .05)
        return sigma, mse(a, sigma)

    a = minimize(lambda a: fit_volatility(a)[1], .001, .5)
    sigma, error = fit_volatility(a)
    return a, sigma, sqrt(error)


def main():
    parser = ArgumentParser(description="Price and hedge a synthetic 2Y x 5Y payer swaption.")
    parser.add_argument("--sweep", action="store_true", help="print a CSV of parallel curve shocks")
    args = parser.parse_args()

    def curve(t):
        return exp(-(.025 - .01 * exp(-t / 5)) * t)

    quotes = [(1, 2, 69), (1, 10, 55), (2, 5, 62), (5, 2, 63), (5, 10, 48), (10, 5, 47)]
    a, sigma, rmse = calibrate(curve, quotes)
    strike, _ = swap(curve, 2, 5)
    option = PayerSwaption(curve, 2, 5, strike, a, sigma)
    price = option.price()

    def values(bump):
        def bumped(t):
            return curve(t) * exp(-bump * t)

        rate, annuity = swap(bumped, 2, 5)
        return PayerSwaption(bumped, 2, 5, strike, a, sigma).price(), (rate - strike) * annuity

    up, swap_up = values(.0001)
    down, swap_down = values(-.0001)
    hedge = -(up - down) / (swap_up - swap_down)
    notional = 1_000_000

    def scenario(bp):
        shocked, swap_shocked = values(bp / 10_000)
        pnl = shocked - price
        return pnl * notional, (pnl + hedge * swap_shocked) * notional

    if args.sweep:
        print("shock_bp,unhedged_pnl,hedged_pnl")
        for bp in (-50, -10, -1, 0, 1, 10, 50):
            pnl, hedged = scenario(bp)
            print(f"{bp},{pnl:.6f},{hedged:.6f}")
        return

    estimate, se = option.monte_carlo()
    pnl, hedged = scenario(10)
    print(f"Calibration: a={a:.4f}, sigma={sigma:.6f}, RMSE={rmse:.2f} bp/sqrt(year)")
    print(f"2Y x 5Y payer price: {price * notional:.2f}")
    print(f"+10 bp P&L: {pnl:.2f} unhedged, {hedged:.2f} hedged")
    print(f"Monte Carlo: {estimate * notional:.2f} (SE {se * notional:.2f})")
    if not (0 < se < float("inf") and abs(estimate - price) <= 4 * se):
        raise RuntimeError("Monte Carlo price differs by more than four standard errors")


if __name__ == "__main__":
    main()
