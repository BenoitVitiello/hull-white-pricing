# Hull–White Swaption Pricing

This project prices a European payer swaption in Python and C#. It calibrates the one-factor Hull–White model to six synthetic quotes, checks the analytic price by Monte Carlo and tests a fixed hedge under seven parallel shifts of the yield curve.

## Run

```bash
python3 hull_white.py                 # Python 3.11+
dotnet run --project HullWhite.csproj  # .NET 9 or 10 SDK
```

Either command runs the complete example. [Python](hull_white.py) and [C#](HullWhite.cs) use the same inputs and require no third-party packages.

## Example

The option expires in two years and gives the holder the right to pay a fixed rate and receive a floating rate on a five-year swap. Its strike is the initial forward swap rate, **2.4477%**. The notional is 1,000,000. Prices and changes in value are in the same currency as the notional.

| Metric | Result |
| --- | ---: |
| In-sample normal-volatility RMSE | 0.92 bp/√year |
| Analytic payer price | 15,579.10 |
| P&L after a +10 bp parallel shift | +2,325.31 |
| P&L after the same shift, with a receiver swap hedge | +107.11 |

The fitted mean reversion is `a = 0.0715` per year and the short-rate volatility is `sigma = 0.007638` in decimal rates per √year. The swaption used in this example is one of the six calibration instruments.

## How much risk does the hedge remove?

To estimate first-order sensitivity (DV01), take half the difference between the values at +1 and −1 basis point (bp). This gives **222.81** for the option and **459.49** for a payer swap with the same dates, strike and notional. To offset the option's sensitivity, the hedge takes the opposite side of the swap and receives fixed. Multiplying the original notional by the ratio of the two unrounded sensitivities gives a **receiver swap notional of 484,907**. The hedge stays fixed across all seven scenarios.

Run either command to print the scenarios as CSV.

```bash
python3 hull_white.py --sweep
dotnet run --project HullWhite.csproj -- --sweep
```

| Parallel shock | P&L without hedge | P&L with hedge |
| ---: | ---: | ---: |
| −50 bp | −8,715.03 | +2,676.49 |
| −10 bp | −2,129.98 | +108.06 |
| −1 bp | −221.83 | +1.08 |
| 0 bp | 0.00 | 0.00 |
| +1 bp | +223.79 | +1.08 |
| +10 bp | +2,325.31 | +107.11 |
| +50 bp | +13,455.50 | +2,559.96 |

For a shift $b$ in decimal rates the program uses $P_b(0,t)=P(0,t)e^{-bt}$, holding the strike and model parameters fixed. One bp equals 0.0001. At ±1 bp, the two hedged P&Ls coincide because the swap cancels the central first difference of the option price. Curvature explains the residual P&L, which grows with the size of the shock.

These are instantaneous revaluations on a synthetic curve. They exclude transaction costs, volatility shocks, time decay and changes in curve shape.

## Verification

Run the following command at the repository root.

```bash
python3 -m unittest -v
```

The tests cover the zero-volatility and zero-mean-reversion limits, a one-payment bond-put benchmark, parameter recovery from synthetic quotes, and the hedge's central difference. With the .NET SDK on the path, the suite also runs the C# example and compares its deterministic outputs against Python, including all seven scenarios. The cross-language test is skipped on Python-only machines.

Each program uses seed 42 and checks its own Monte Carlo price against the analytic value within four estimated standard errors. Different random number generators give different samples. For example, Python 3.11.9 produced **15,619.31** (standard error 99.49) and .NET SDK 10.0.203 produced **15,673.96** (standard error 99.37). Both use the same model assumptions, so the comparison checks implementation consistency only.

## Model

The example uses a single curve, annual payments and times in years. The initial discount curve is $P(0,t)=\exp[-(0.025-0.01e^{-t/5})t]$. With $Z \sim N(0,1)$ under the expiry-forward measure, the discount bond at expiry $T$ is

$$
P(T,T+i)=\frac{P(0,T+i)}{P(0,T)}\exp(-\lambda_i Z-\lambda_i^2/2),\qquad
\lambda_i=\sigma\sqrt{\frac{1-e^{-2aT}}{2a}}\frac{1-e^{-ai}}{a}.
$$

At zero mean reversion, the loading reduces to $\lambda_i=\sigma i\sqrt{T}$. For strike $K$ and $n$ payments, the option pays $\max(1-P(T,T+n)-K\sum_{i=1}^{n}P(T,T+i),0)$ per unit of notional. The pricer uses bisection to locate the exercise threshold in $[-12,12]$, then integrates the exercised cash flows with Gaussian CDFs. Monte Carlo draws 50,000 samples of the same terminal factor and reports its standard error.

For each at-the-money (ATM) swaption, the model's normal volatility under the Bachelier convention is its price per unit of notional divided by $A\sqrt{T/(2\pi)}$, where $A=\sum_{i=1}^nP(0,T+i)$ is the swap annuity. Calibration minimizes the mean squared error across the six quoted volatilities. The nested searches use $0.001\le a\le 0.5$ and $0.0001\le \sigma\le 0.05$, with equal weight on each quote.

[Hull & White (1990)](https://doi.org/10.1093/rfs/3.4.573) · [Jamshidian (1989)](https://doi.org/10.1111/j.1540-6261.1989.tb02413.x) · [MIT License](LICENSE)
