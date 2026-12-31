using System;
using System.Globalization;
using System.Linq;
using static System.Math;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
if (args.Length != 0 && args is not ["--sweep"])
{
    Console.Error.WriteLine("Usage: HullWhite [--sweep]");
    Environment.ExitCode = 2;
    return;
}

static double Curve(double t) => Exp(-(.025 - .01 * Exp(-t / 5)) * t);

(int Expiry, int Tenor, double VolBps)[] quotes =
    [(1, 2, 69), (1, 10, 55), (2, 5, 62), (5, 2, 63), (5, 10, 48), (10, 5, 47)];
var (a, sigma, rmse) = Calibrate(Curve, quotes);
var (strike, _) = Swap(Curve, 2, 5);
var option = new PayerSwaption(Curve, 2, 5, strike, a, sigma);
double price = option.Price();

(double Option, double Swap) Values(double bump)
{
    double Bumped(double t) => Curve(t) * Exp(-bump * t);
    var (rate, annuity) = Swap(Bumped, 2, 5);
    return (new PayerSwaption(Bumped, 2, 5, strike, a, sigma).Price(), (rate - strike) * annuity);
}

var (up, swapUp) = Values(.0001);
var (down, swapDown) = Values(-.0001);
double hedge = -(up - down) / (swapUp - swapDown);
const double notional = 1_000_000;

(double Pnl, double Hedged) Scenario(int bp)
{
    var (shocked, swapShocked) = Values(bp / 10_000.0);
    double change = shocked - price;
    return (change * notional, (change + hedge * swapShocked) * notional);
}

if (args is ["--sweep"])
{
    Console.WriteLine("shock_bp,unhedged_pnl,hedged_pnl");
    foreach (int bp in new[] { -50, -10, -1, 0, 1, 10, 50 })
    {
        var (raw, covered) = Scenario(bp);
        Console.WriteLine($"{bp},{raw:F6},{covered:F6}");
    }
    return;
}

var (estimate, se) = option.MonteCarlo();
var (pnl, hedged) = Scenario(10);
Console.WriteLine($"Calibration: a={a:F4}, sigma={sigma:F6}, RMSE={rmse:F2} bp/sqrt(year)");
Console.WriteLine($"2Y x 5Y payer price: {price * notional:F2}");
Console.WriteLine($"+10 bp P&L: {pnl:F2} unhedged, {hedged:F2} hedged");
Console.WriteLine($"Monte Carlo: {estimate * notional:F2} (SE {se * notional:F2})");
if (!(se > 0 && double.IsFinite(se) && Abs(estimate - price) <= 4 * se))
    throw new InvalidOperationException("Monte Carlo price differs by more than four standard errors");

static (double Strike, double Annuity) Swap(Func<double, double> discount, int expiry, int tenor)
{
    if (expiry < 0 || tenor < 1)
        throw new ArgumentException("Expected a nonnegative expiry and a positive tenor");
    var payments = Enumerable.Range(1, tenor)
        .Select(year => PayerSwaption.DiscountFactor(discount, (double)expiry + year)).ToArray();
    double annuity = payments.Sum();
    double floating = PayerSwaption.DiscountFactor(discount, expiry) - payments[^1];
    return (floating / annuity, annuity);
}

static double Minimize(Func<double, double> objective, double low, double high)
{
    for (int i = 0; i < 32; i++)
    {
        double left = (2 * low + high) / 3, right = (low + 2 * high) / 3;
        if (objective(left) < objective(right))
            high = right;
        else
            low = left;
    }
    return (low + high) / 2;
}

static (double A, double Sigma, double Rmse) Calibrate(
    Func<double, double> discount, (int Expiry, int Tenor, double VolBps)[] quotes)
{
    if (quotes.Length == 0)
        throw new ArgumentException("At least one calibration quote is required");
    var instruments = quotes.Select(quote =>
    {
        if (quote.Expiry <= 0 || !double.IsFinite(quote.VolBps) || quote.VolBps < 0)
            throw new ArgumentException("Calibration requires a positive expiry and finite nonnegative volatility");
        var (strike, annuity) = Swap(discount, quote.Expiry, quote.Tenor);
        double priceToBps = 10_000 / (annuity * Sqrt(quote.Expiry / (2 * PI)));
        return (quote.Expiry, quote.Tenor, quote.VolBps, Strike: strike, PriceToBps: priceToBps);
    }).ToArray();

    double Mse(double a, double sigma) => instruments.Average(quote =>
        Pow(new PayerSwaption(discount, quote.Expiry, quote.Tenor, quote.Strike, a, sigma).Price()
            * quote.PriceToBps - quote.VolBps, 2));

    (double Sigma, double Mse) FitVolatility(double a)
    {
        double sigma = Minimize(s => Mse(a, s), .0001, .05);
        return (sigma, Mse(a, sigma));
    }

    double a = Minimize(a => FitVolatility(a).Mse, .001, .5);
    var (sigma, error) = FitVolatility(a);
    return (a, sigma, Sqrt(error));
}

sealed class PayerSwaption
{
    private readonly double discount;
    private readonly (double Weight, double Vol)[] cashflows;

    public PayerSwaption(Func<double, double> curve, double expiry, int tenor, double strike, double a, double sigma)
    {
        if (tenor < 1)
            throw new ArgumentOutOfRangeException(nameof(tenor));
        if (!(double.IsFinite(expiry) && double.IsFinite(strike) && double.IsFinite(a) && double.IsFinite(sigma))
            || expiry < 0 || a < 0 || sigma < 0)
            throw new ArgumentException("Expected finite inputs and nonnegative expiry, a and sigma");
        discount = DiscountFactor(curve, expiry);
        double scale = sigma * Sqrt(Loading(2 * a, expiry));
        cashflows = Enumerable.Range(1, tenor).Select(year =>
            ((strike + (year == tenor ? 1 : 0)) * DiscountFactor(curve, expiry + year) / discount,
             scale * Loading(a, year))).ToArray();
    }

    internal static double DiscountFactor(Func<double, double> curve, double t)
    {
        double value = curve(t);
        if (!double.IsFinite(value) || value <= 0)
            throw new ArgumentException($"Expected a finite positive discount factor at t={t}");
        return value;
    }

    private static double Loading(double a, double years) => a == 0 ? years : -double.ExpM1(-a * years) / a;

    private double Payoff(double z) => Max(1 - cashflows.Sum(c => c.Weight * Exp(-c.Vol * (z + c.Vol / 2))), 0);

    public double Price()
    {
        var (finalWeight, finalVol) = cashflows[^1];
        if (finalVol == 0)
            return discount * Payoff(0);
        if (finalWeight <= 0)
            return discount * (1 - cashflows.Sum(c => c.Weight));

        double low = -12, high = 12;
        for (int i = 0; i < 40; i++)
        {
            double middle = (low + high) / 2;
            if (Payoff(middle) > 0)
                high = middle;
            else
                low = middle;
        }
        double threshold = (low + high) / 2;
        return discount * Max(NormalCdf(-threshold) - cashflows.Sum(c => c.Weight * NormalCdf(-threshold - c.Vol)), 0);
    }

    public (double Price, double Se) MonteCarlo(int paths = 50_000)
    {
        if (paths < 2)
            throw new ArgumentOutOfRangeException(nameof(paths));
        var rng = new Random(42);
        var samples = new double[paths];
        for (int i = 0; i < paths; i++)
        {
            double z = Sqrt(-2 * Log(1 - rng.NextDouble())) * Cos(2 * PI * rng.NextDouble());
            samples[i] = discount * Payoff(z);
        }
        double mean = samples.Average();
        double variance = samples.Sum(sample => Pow(sample - mean, 2)) / (paths - 1);
        return (mean, Sqrt(variance / paths));
    }

    private static double NormalCdf(double x)
    {
        if (Abs(x) >= 8)
            return x < 0 ? 0 : 1;
        double term = x, sum = x;
        for (int k = 3; k < 200; k += 2)
        {
            term *= x * x / k;
            if (sum + term == sum)
                break;
            sum += term;
        }
        return Clamp(.5 + sum * Exp(-x * x / 2) / Sqrt(2 * PI), 0, 1);
    }
}
