---
title: "Heston Calibration: What Remains Unfitted and How to Stabilize the Parameters"
date: 2026-10-30
draft: false
math: true
ShowToc: true
TocOpen: false
tags: ["heston", "calibration", "stochastic-volatility", "levenberg-marquardt", "regularization"]
---

## Why This Matters

In the previous [Heston article]({{< ref "heston.md" >}}) we priced forward starting and barrier options assuming the model parameters were already known. In practice they come from calibrating the model to vanilla option quotes. Calibration can look like a routine exercise, but getting a good fit involves several choices: the objective function to minimize, the optimizer to search with, and the safeguards that keep the search converging reliably. Yet a good fit is only the starting point. Before the parameters are used to price exotics, two further checks are worth making. The first is how closely the model matches the market: the misses show where the model should not be applied blindly. The second is how stable the parameters are. If small moves in the quotes shift them noticeably from one calibration to the next, exotic prices and hedges become unstable as well.

## Calibration Step by Step

### The Objective Function

The first question in calibration is what the model should match. The intuitive answer is the market quotes themselves, the prices of the vanilla options. But absolute price error is problematic. With the underlying at 100, an error of <span class="tex2jax_ignore">&#36;0.10</span> on a long dated option near the money, worth about <span class="tex2jax_ignore">&#36;15</span>, is under 1% of its value. The same error on a short dated option away from the money, worth about <span class="tex2jax_ignore">&#36;0.20</span>, is half its value. Treating the two errors equally means accepting a miss of half an option's value as no worse than a rounding error on another.

To handle this scaling issue, let's take a closer look at the Black-Scholes model, where the price depends on five inputs: spot, strike, rate, time to maturity and vol. For a given option contract, with the rate taken as deterministic, the first four are known, so the option price is driven only by the uncertain vol. A price error can therefore be expressed as a vol error scaled by the sensitivity of the price to vol, which is vega,

$$C_i^{\text{model}} - C_i^{\text{mkt}} \approx \text{Vega}_i\,\left(\sigma_i^{\text{model}} - \sigma_i^{\text{mkt}}\right).$$

For anyone who doesn't see this directly, a first order Taylor expansion of the model price around the market implied vol gives the same result.

A long dated option near the money has a much larger vega than a short dated option away from the money. The <span class="tex2jax_ignore">&#36;0.10</span> price error on the <span class="tex2jax_ignore">&#36;15</span> option therefore translates to roughly 0.13 vol points, and on the <span class="tex2jax_ignore">&#36;0.20</span> option to about 3.3 vol points. As a result, a fit in vol works much harder on reducing the error in the second option, while a fit in price would treat the two the same. Our calibration therefore matches the Black-Scholes implied vols rather than the option prices. For quote $i$, the residual is

$$r_i(p) = \sigma_i^{\text{model}}(p) - \sigma_i^{\text{mkt}}, \qquad p = (v_0, \kappa, \theta, \xi, \rho),$$

where $\sigma_i^{\text{model}}$ is the implied vol of the Heston price. Compared with matching prices, the extra cost is one implied vol inversion per quote at each evaluation. A common alternative skips the inversion and applies the price error and vol error relation above, dividing the price error by the market vega. Both measure the miss in vol, but the vega version is only a first order approximation of it. In this article we invert and match the vol directly.

When bid and ask quotes are available, the residual can also be scaled by each quote's bid ask spread converted to vol,

$$r_i(p) = \frac{\sigma_i^{\text{model}}(p) - \sigma_i^{\text{mid}}}{\sigma_i^{\text{ask}} - \sigma_i^{\text{bid}}},$$

so that each miss is measured against how precisely the market knows that quote, and wide spread quotes, typically in the wings, count less. In this exercise we use the unscaled version.

The objective combines the residuals into a single number to minimize, their sum of squares,

$$f(p) = \frac{1}{2}\sum_{i} r_i(p)^2,$$

where the factor of one half only tidies the derivatives. We report the fit as the root mean square error over the $N$ quotes,

$$\text{RMSE} = \sqrt{\frac{1}{N}\sum_i r_i(p)^2},$$

together with the largest individual miss, since an average over many quotes can hide a few bad ones. A heatmap of the residuals across the grid is also useful, showing whether the misses are spread out or concentrated.

### The Target Surface

The surface we will be using is hypothetical, generated to resemble the implied vol surface of options on E-mini S&P 500 futures as of October 16, 2026[^data]: a steep put skew at short maturities that flattens with time, a rising at the money term structure, and call wing vols that keep falling above the forward, turning back up only at short maturities.

| Expiry | 80% | 85% | 90% | 95% | 97.5% | 100% | 102.5% | 105% | 110% | 115% | 120% |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1W | 45.73 | 40.91 | 32.73 | 21.22 | 16.73 | 13.97 | 11.74 | 10.36 | 14.00 | 17.72 | 20.43 |
| 2W | 35.17 | 31.51 | 25.89 | 19.26 | 16.54 | 14.18 | 11.96 | 10.49 | 10.63 | 13.16 | 15.10 |
| 3W | 30.67 | 27.56 | 23.42 | 18.74 | 16.51 | 14.33 | 12.17 | 10.65 | 10.24 | 11.26 | 12.78 |
| 1M | 27.77 | 25.18 | 22.08 | 18.45 | 16.51 | 14.48 | 12.41 | 10.86 | 10.28 | 10.76 | 11.49 |
| 2M | 24.84 | 22.84 | 20.65 | 18.06 | 16.55 | 14.90 | 13.16 | 11.65 | 10.52 | 10.74 | 11.23 |
| 3M | 23.98 | 22.10 | 20.12 | 17.89 | 16.61 | 15.22 | 13.76 | 12.38 | 10.87 | 10.79 | 11.14 |
| 4M | 23.42 | 21.64 | 19.79 | 17.79 | 16.69 | 15.50 | 14.26 | 13.05 | 11.34 | 10.93 | 11.11 |
| 5M | 23.01 | 21.31 | 19.58 | 17.75 | 16.77 | 15.74 | 14.66 | 13.59 | 11.85 | 11.15 | 11.14 |
| 6M | 22.68 | 21.06 | 19.42 | 17.74 | 16.86 | 15.94 | 14.99 | 14.04 | 12.36 | 11.44 | 11.23 |
| 9M | 21.95 | 20.55 | 19.17 | 17.80 | 17.11 | 16.42 | 15.72 | 15.02 | 13.66 | 12.54 | 11.86 |
| 1Y | 21.46 | 20.24 | 19.06 | 17.90 | 17.33 | 16.77 | 16.21 | 15.65 | 14.56 | 13.55 | 12.74 |
| 2Y | 20.52 | 19.73 | 18.98 | 18.26 | 17.91 | 17.57 | 17.24 | 16.92 | 16.29 | 15.69 | 15.13 |
| 3Y | 20.13 | 19.55 | 19.00 | 18.47 | 18.22 | 17.98 | 17.74 | 17.50 | 17.05 | 16.62 | 16.22 |
| 4Y | 19.92 | 19.46 | 19.02 | 18.61 | 18.41 | 18.22 | 18.03 | 17.85 | 17.50 | 17.16 | 16.84 |

The columns are forward moneyness $K/F$, and the vols are in percent. In log terms we keep the convention of the earlier vol articles, $x = \ln(F/K)$, so 105% corresponds to $x \approx -0.049$.

With 154 quotes on the surface, it is tempting to feed them all to the calibration. But a surface is usually more reliable near the money, where liquidity is concentrated, and less so in the wings, particularly at short maturities. For E-mini S&P 500 options, the exchange lists finely spaced short dated strikes only between about 90% and 105% of the money, while strikes in the far wings are sparse or not listed at all and seldom trade, so implied vols there are closer to estimates than quotes. Without bid and ask we cannot downweight them through the scaled residual, and even with spreads, points with no listed strike behind them are usually removed rather than downweighted. We therefore omit the short dated deep wing quotes, keeping only those within about 2.5 standard deviations of the forward: $|x| \le 2.5\,\sigma_{\text{ref}}\sqrt{T}$. The reference vol $\sigma_{\text{ref}}$ is set at 18%, close to the long dated at the money level. Since the forward price diffuses less over short horizons, the window is narrow at short maturities and wide at long ones: at one week it spans roughly 94% to 106%, and from three months on it covers the whole grid. The cutoff is a judgment rather than a rule. The cut leaves 133 of the 154 quotes. Even when every point on the surface is reliable, including all of them in the calibration, instead of dropping the short dated wings, poses problems of its own, as we will see in [The Cost of Fitting the Short Dated Deep Wings](#the-cost-of-fitting-the-short-dated-deep-wings).

### The Initial Guess

The solver needs a starting point, and a good one helps it converge faster and avoid settling in the wrong place. Rather than guess blindly, we can read a rough answer off the surface. In the previous article, when discussing [what sets the forward smile]({{< ref "heston.md#what-sets-the-forward-smile" >}}), we saw that $v_0$ and $\theta$ set the level and $\rho\xi$ sets the skew. The same split tells us where on the surface to look for each, with the at the money term structure supplying $\kappa$.

**Initial variance, $v_0$.** This is the variance today. Over a very short horizon the variance has little time to move away from it, so the at the money implied vol of the shortest expiry is close to $\sqrt{v_0}$. We use the at the money quote rather than the wings, since the wings also carry the skew and curvature. On our surface the one week at the money vol is 13.97%, so a guess for $v_0$ is $0.1397^2 = 0.0195$.

**Long run variance, $\theta$.** This is the level the variance reverts to, so the longest expiry, whose average variance covers the longest horizon, gives the natural estimate. On our surface the four year at the money vol is 18.22%, so a guess for $\theta$ is $0.1822^2 = 0.0332$.

**Mean reversion speed, $\kappa$.** $\kappa$ measures how fast the variance reverts to its mean. Given the variance dynamics

$$dv_t = \kappa(\theta - v_t)\,dt + \xi\sqrt{v_t}\,dW_t^v,$$

the expected gap between the variance and $\theta$ decays exponentially at rate $\kappa$,

$$\mathbb{E}[v_t] - \theta = (v_0 - \theta)\,e^{-\kappa t}.$$

The at the money vol at maturity $T$ reflects the average of this path rather than its value at $T$. Averaging over $[0, T]$, the average variance $\bar V_T = \frac1T\int_0^T v_t\,dt$ has mean

$$E[\bar V_T] = \theta + (v_0 - \theta)\,\frac{1 - e^{-\kappa T}}{\kappa T},$$

so the average has closed half the gap when $(1 - e^{-\kappa T})/(\kappa T) = 1/2$, that is when $\kappa T \approx 1.6$. On our surface the halfway variance, $(0.1397^2 + 0.1822^2)/2 = 0.0264$, a vol of about 16.2%, falls between the six and nine month expiries at about $T = 0.65$ years. So a guess for $\kappa$ is $1.6/0.65 \approx 2.4$.

**Skew, $\rho\xi$.** In the previous article we derived the [short maturity skew]({{< ref "heston.md#departures-from-market-behavior" >}}),

$$\text{ATM skew} \approx \frac{\rho\xi}{4\sigma_0}, \qquad \sigma_0 = \sqrt{v_0}.$$

The one week skew on our surface, measured between 97.5% and 102.5%, is $(11.74 - 16.73)/100$ divided by $\ln 1.025 - \ln 0.975$, about $-1.0$. With $\sigma_0 \approx 14\%$, this gives $\rho\xi \approx 4 \times 0.14 \times (-1.0) \approx -0.56$. The skew fixes only the product, so the split between the two needs another input. A quick check of daily SPX returns against changes in the squared VIX gives a correlation of about $-0.7$, so we take $\rho = -0.7$, which leaves $\xi \approx 0.56/0.7 = 0.8$.

Our initial guess is therefore $v_0 = 0.0195$, $\theta = 0.0332$, $\kappa = 2.4$, $\xi = 0.8$ and $\rho = -0.7$.

### The Solver

The solver has two parts: a vanilla option pricer fast enough to be evaluated many times, and a least squares optimizer that minimizes the objective function over the five parameters.

#### A Pricer Fast Enough to Search With

The pricer is the one from [pricing a vanilla option]({{< ref "heston.md#pricing-a-vanilla-option" >}}) in the previous Heston article. When deriving it, we multiplied the call payoff by a damping factor $e^{-\alpha X}$ with $\alpha > 1$. The payoff itself grows without bound in the log price $X$, so it has no Fourier transform; the damped payoff decays, so it can be transformed, and the price reduces to a single integral,

$$C = \frac{e^{-rT}}{\pi}\int_{0}^{\infty}\operatorname{Re}\left[\frac{K^{1-s}}{s(s-1)}\,\phi(u - i\alpha)\right]du, \qquad s = \alpha + iu,$$

where $\phi$ is the characteristic function of the log price.

##### Choosing the Damping Factor

In theory $\alpha$ does not change the price, since the damping is undone when the payoff is reconstructed. In numerical integration this still holds for adaptive methods such as SciPy's `quad`, which keeps halving the subinterval with the largest error estimate and evaluating each half at 15 new points, until the total error estimate is small, and so reaches the same price for any valid $\alpha$. In the previous article's [pricing a vanilla option]({{< ref "heston.md#pricing-a-vanilla-option" >}}) section, we checked with `quad` that the four year at the money call comes out at <span class="tex2jax_ignore">&#36;21.1611</span> for any $\alpha$ from 1.1 to 10.

In production, a fixed grid is often preferred over adaptive integration because it makes pricing much faster. The strike enters the integrand only through the payoff transform $K^{1-s}/(s(s-1))$, so the values of $\phi(u - i\alpha)$ on a fixed grid of $u$ can be computed once per expiry and reused for every option sharing that maturity. The fixed grid version replaces `quad` with the trapezoidal rule on the same integrand, reusing `heston_phi` from the previous article:

```python
def heston_call_grid(S0, K, T, r, v0, kappa, theta, xi, rho, alpha, n=128, u_max=200.0):
    u = np.linspace(0.0, u_max, n)                  # fixed grid, shared by every strike at this T
    phi = heston_phi(u - 1j * alpha, T, np.log(S0), v0, r, kappa, theta, xi, rho)
    s = alpha + 1j * u
    f = (K**(1 - s) / (s * (s - 1)) * phi).real
    return np.exp(-r * T) / np.pi * np.trapezoid(f, u)
```

Unlike the adaptive method, a fixed grid price is sensitive to the choice of $\alpha$, since $\alpha$ sets the shape of the integrand. With 128 equally spaced points on $[0, 200]$, the errors in vol points against `quad` are:

| Quote | $\alpha = 1.5$ | $\alpha = 3$ | $\alpha = 6$ | $\alpha = 10$ | $\alpha = 30$ |
|---|---|---|---|---|---|
| 1 week ATM | +282 | +0.60 | 0.00 | 0.00 | 0.00 |
| 1 year ATM | +39.6 | +0.08 | 0.00 | 0.00 | 0.00 |
| 4 years ATM | +20.2 | +0.04 | 0.00 | 0.00 | fails\* |

\*Returns an unrealistic price of <span class="tex2jax_ignore">&#36;716,745</span>.

In our example, a small $\alpha$ of 1.5 does poorly. To understand why, it helps to see the shape of the integrand under different values of $\alpha$. The figure plots the integrand of the four year at the money call for $\alpha$ of 1.5, 6 and 30, with the points of the 128 point grid marked:

{{< damping_integrand >}}

At $\alpha = 1.5$ the integrand is a tall narrow peak at $u = 0$ that collapses within about 0.4, while the grid points are 1.6 apart, so the grid steps over the peak and misjudges its area. Pricing accurately with a small $\alpha$ needs a much denser grid, which makes the computation expensive: at $\alpha = 1.5$ it takes about 1,024 points to match `quad` across these quotes. At $\alpha = 6$ the peak has flattened into a smooth curve that the grid follows closely. Larger $\alpha$ values bring no gain here and pose a different problem. The integrand swings between large positive and large negative values, and the price is what remains after those swings nearly cancel, so any error in integrating them is amplified relative to the price. For the four year at the money call, priced at about <span class="tex2jax_ignore">&#36;14.29</span>, the integrand at $u = 0$ is about 4.2 at $\alpha = 6$ and 640 million at $\alpha = 30$, where the third panel swings by hundreds of millions either way. The 128 point grid can no longer resolve those swings and returns <span class="tex2jax_ignore">&#36;716,745</span> instead of <span class="tex2jax_ignore">&#36;14.29</span>, above the forward price, so no implied vol exists.

We therefore choose $\alpha = 6$, and a check against `quad` across all 133 quotes gives a mean error of about 0.01 vol points. In fact, for this surface any $\alpha$ from about 5 to 15 is equally accurate; we take 6, toward the lower end, to stay clear of the large $\alpha$ problems when the optimizer tries parameters far from the fit.

##### The Little Heston Trap

Besides the choice of $\alpha$, the form in which the characteristic function is written also matters. Heston's original paper writes it as

$$\phi(z) = \exp\left(A(\tau) + B(\tau)\,v_0 + iz x_0\right),$$

$$A(\tau) = izr\tau + \frac{\kappa\theta}{\xi^2}\left[(b + d)\tau - 2\log\frac{1 - \tilde g e^{d\tau}}{1 - \tilde g}\right], \qquad B(\tau) = \frac{b + d}{\xi^2}\cdot\frac{1 - e^{d\tau}}{1 - \tilde g e^{d\tau}},$$

$$b = \kappa - \rho\xi iz, \qquad d = \sqrt{b^2 + \xi^2(z^2 + iz)}, \qquad \tilde g = \frac{b + d}{b - d},$$

where $\tau$ is the time to maturity, $x_0$ the log spot, and $z = u - i\alpha$ in the pricing integral. Because $z$ is complex, so are $b$, $d$ and the argument of the logarithm in $A$. In this form the logarithm can jump as $u$ increases, and the price comes out wrong at long maturities: at our fitted parameters, the two year at the money call comes out at <span class="tex2jax_ignore">&#36;11.07</span> instead of <span class="tex2jax_ignore">&#36;9.86</span>. The pricer in the [previous article]({{< ref "heston.md#pricing-a-vanilla-option" >}}) already uses the safe form of Albrecher et al. (2007), which replaces $d$ by $-d$:

$$A(\tau) = izr\tau + \frac{\kappa\theta}{\xi^2}\left[(b - d)\tau - 2\log\frac{1 - g e^{-d\tau}}{1 - g}\right], \qquad B(\tau) = \frac{b - d}{\xi^2}\cdot\frac{1 - e^{-d\tau}}{1 - g e^{-d\tau}}, \qquad g = \frac{b - d}{b + d}.$$

The two forms are the same function mathematically. The difference is only numerical, and the $-d\tau$ representation avoids the little Heston trap.

<details style="margin-bottom: 1.5em;">
<summary>Why the logarithm jumps</summary>

The exponential repeats in the imaginary direction: $e^{2\pi i} = 1$, so $e^{z + 2\pi i} = e^z$ for any $z$. Its inverse is therefore not unique. Writing a complex number as $w = re^{i\theta}$, its logarithm is $\ln r + i\theta$, and the angle $\theta$ is only defined up to full turns, so every $w$ has infinitely many logarithms spaced $2\pi i$ apart. Software has to return one, and by convention returns the principal value, with imaginary part between $-\pi$ and $\pi$.

That choice breaks continuity on the negative real axis. Take $w = e^{i\theta}$ moving round the unit circle:

| $\theta$ | 177° | 178° | 179° | 180° | 181° | 182° | 183° |
|---|---|---|---|---|---|---|---|
| True logarithm $i\theta$ | $3.089i$ | $3.107i$ | $3.124i$ | $3.142i$ | $3.159i$ | $3.176i$ | $3.194i$ |
| Principal value | $3.089i$ | $3.107i$ | $3.124i$ | $3.142i$ | $-3.124i$ | $-3.107i$ | $-3.089i$ |

The point barely moves, but its computed logarithm drops by $2\pi i$.

In the original form, the argument of the logarithm, $w(u) = (1 - \tilde g e^{d\tau})/(1 - \tilde g)$, spirals around the origin as $u$ increases, and at long maturities it crosses the negative real axis again and again. Each crossing makes the computed logarithm jump by $2\pi i$. The jump would cancel inside $\phi = e^{A + \cdots}$ if the logarithm entered with coefficient 1, but it is multiplied by $2\kappa\theta/\xi^2$, about 0.64 at our fitted parameters. Each crossing therefore rotates $\phi$ by 0.64 of a full turn, and the integrand jumps with it. In the safe form the argument $(1 - g e^{-d\tau})/(1 - g)$ stays clear of the negative real axis, as Albrecher et al. (2007) showed, so the principal value is always the right one.

</details>

#### The Least Squares Optimizer

With a pricer and the objective function $f(p)$, we need a way to search. Calibration has 133 quotes and five unknowns, and five parameters cannot set 133 residuals to zero, so there is no root to find. The question changes from where the error is zero to where the objective is smallest. At the minimum, $f$ is still positive but its slope is zero, so we look for the root of $f'$ instead, a problem we already know how to solve in one variable. The [implied vol article]({{< ref "newton_vs_brent_vol_solver.md" >}}) solved it with Newton's method, finding the vol at which the Black-Scholes price matches a single quote, the root of

$$g(\sigma) = C^{\text{BS}}(\sigma) - C^{\text{mkt}},$$

by stepping $\sigma_{n+1} = \sigma_n - g(\sigma_n)/g'(\sigma_n)$, with vega as $g'$. The Newton step applied to $f'$ is

$$p_{n+1} = p_n - \frac{f'(p_n)}{f''(p_n)}.$$

For now we treat $p$ as a single parameter; the five parameter version follows below. The slope $f'$ sets the direction of the step: where it is positive, $f$ rises as $p$ increases, so the step lowers $p$; where it is negative, the step raises $p$, so the step always heads downhill. The curvature $f''$ sets the size of the step: dividing the slope by the curvature turns it into the distance to travel. To see why, take a parabola with its minimum at $p^\ast$ and curvature $c$,
$$f(p) = \tfrac{1}{2}\,c\,(p - p^\ast)^2.$$
Its slope is $f'(p) = c\,(p - p^\ast)$, so the distance to the minimum is $p - p^\ast = f'(p)/c$.

To take the Newton step on the objective function, $f(p) = \tfrac12\sum_i r_i(p)^2$, we need its slope and curvature. Writing $r_i' = dr_i/dp$ for the sensitivity of residual $i$ to the parameter, the chain rule gives

$$f' = \sum_i r_i\,r_i', \qquad f'' = \sum_i (r_i')^2 + \sum_i r_i\,r_i''.$$

The second term of $f''$ needs second derivatives of every residual, which are noisy to compute by bumping. Each is multiplied by its residual, and near a good fit the residuals are small, so we drop that term and take the Newton step with the curvature that remains:

$$\Delta p = p_{n+1} - p_n = -\frac{\sum_i r_i\,r_i'}{\sum_i (r_i')^2}.$$

This is the **Gauss-Newton** method: Newton's method for $f' = 0$, with the curvature approximated by dropping the $r_i\,r_i''$ term. Each quote pulls on the step in proportion to its error times its sensitivity: a quote that is badly fitted (large $r_i$) but does not respond to the parameter ($r_i'$ close to zero) contributes little, since moving the parameter cannot improve its fit. With a single quote, minimizing the squared error is equivalent to finding the root of $r$, and the step reduces to $-r/r'$, the regular Newton step used in the implied vol article.

With five parameters, each quote has five sensitivities. We switch to matrix form and collect them in the Jacobian $J$, a $133 \times 5$ matrix with one row per quote and one column per parameter, $J_{ij} = \partial r_i/\partial p_j$. Writing $r = (r_1, \dots, r_{133})^\top$ for the column of residuals and $\Delta p$ for the column of five parameter steps, the two sums become matrices,

$$\left(J^\top J\right)\Delta p = -J^\top r.$$

$J^\top r$ is the slope and $J^\top J$ is the curvature, now a $5 \times 5$ matrix. Each column of $J$ comes from bumping one parameter and repricing all 133 quotes, so building $J$ with one-sided bumps takes five passes over the surface per step, on top of the base pass that computes the residuals at the unbumped parameters. The dropped $\sum_i r_i\,r_i''$ term would require second derivatives of each residual, including 10 cross terms that each need an extra repricing with two parameters bumped together, so the approximation also saves computation.

<details style="margin-bottom: 1.5em;">
<summary>Deriving Gauss-Newton directly in matrix form</summary>

The same step can be derived directly in matrix form, without going through the single variable Newton's method. Write $r(p)$ for the residuals evaluated at the parameters $p$, and $r(p + \Delta p)$ for the residuals after the step. Near the current point, replace each residual by its tangent, $r(p + \Delta p) \approx r(p) + J\Delta p$. A linear residual has no second derivative, so this approximation is equivalent to dropping the $\sum_i r_i\,r_i''$ term. The squared error of the linear approximation is

$$\tfrac12\|r + J\Delta p\|^2 = \tfrac12\,r^\top r + \Delta p^\top J^\top r + \tfrac12\,\Delta p^\top J^\top J\,\Delta p.$$

Setting its gradient with respect to $\Delta p$ to zero gives $(J^\top J)\Delta p = -J^\top r$, the Gauss-Newton step. You may recognize this as solving for the coefficients of a linear regression by minimizing the squared error, with $J$ as the explanatory variables and $-r$ as the target.

</details>

#### Overshooting in Gauss-Newton

Starting from the smart initial guess discussed earlier, Gauss-Newton converges:

| Iteration | $v_0$ | $\kappa$ | $\theta$ | $\xi$ | $\rho$ | RMSE (vol points) |
|---|---|---|---|---|---|---|
| 0 | 0.0195 | 2.40 | 0.0332 | 0.80 | −0.700 | 2.16 |
| 1 | 0.0218 | 4.54 | 0.0336 | 0.76 | −0.739 | 0.766 |
| 2 | 0.0211 | 5.51 | 0.0364 | 0.79 | −0.779 | 0.347 |
| 3 | 0.0211 | 5.39 | 0.0366 | 0.79 | −0.780 | 0.347 |
| 4 | 0.0211 | 5.37 | 0.0366 | 0.78 | −0.780 | 0.347 |
| 5 | 0.0211 | 5.36 | 0.0366 | 0.78 | −0.780 | 0.347 |

In our example the error has settled after two steps. But note that $\kappa$ first overshoots to 5.51 and then keeps drifting for several more steps while the error barely improves. The reason is that $\xi$ and $\kappa$ work against each other, as we saw in [what sets the forward smile]({{< ref "heston.md#what-sets-the-forward-smile" >}}): $\xi$ lets the variance wander and $\kappa$ pulls it back, and together they set the curvature of the smile. Raising both in the right proportion therefore leaves the smile, and so the error, almost unchanged, which means the error's second derivative along that move is close to zero: $f''$ in the single parameter case, while with five parameters $J^\top J$ is nearly singular. Dividing by a number that small makes the step large. This is the same problem we have met before. In the [implied vol article]({{< ref "newton_vs_brent_vol_solver.md" >}}), Newton's step divided the price error by vega, so where vega was small, a modest price error became a large step in vol that could overshoot the root or diverge. Gauss-Newton divides by $J^\top J$ in place of vega and can fail the same way, since it always takes the full step and never checks whether the error went down. From a good start, as in our example, the damage is usually limited to a drift in $\kappa$. From a rougher start it gets worse, since the step relies on a linear approximation of the residuals at the current point, and far from the minimum that approximation can be poor. For example, starting from a bad guess, $p = (0.04, 1.0, 0.04, 0.5, -0.5)$, the first step raises the RMSE from 3.56 to 8.52 vol points and pushes $\theta$, the long run variance, to zero, and the next step sends $\kappa$ negative.

#### The Levenberg-Marquardt Method

The root cause of the overshoot is a second derivative close to zero in the denominator of the step. A natural fix is to guard the denominator: in the single parameter case, add to it a positive number $\lambda$, which is not fixed but adjusted at every step, as we will see below,

$$\Delta p = -\frac{f'}{f'' + \lambda}.$$

Where $f''$ is large compared with $\lambda$, the step is almost the Newton step. Where $f''$ is close to zero, the denominator can no longer collapse, and the step becomes $-f'/\lambda$, a short move downhill whose length $\lambda$ controls. In addition to guarding the denominator, we can check whether each step actually lowers the error, which Gauss-Newton never does. The check also sets $\lambda$ at each step: if the error went down, accept the step and lower $\lambda$, trusting the linear approximation more; if not, reject it, raise $\lambda$ and try a shorter step. A common choice is to start $\lambda$ small relative to the second derivative, for example a thousandth of it, and to divide or multiply it by a fixed factor such as 10. The starting value matters little, since the check corrects it within a few steps. Far from the minimum the method moves cautiously downhill, and near it the steps become Gauss-Newton steps. This is the Levenberg-Marquardt method. With five parameters, the damping is added to $J^\top J$,

$$\left(J^\top J + \lambda D\right)\Delta p = -J^\top r,$$

where $D$ decides how the damping is spread across the parameters. The simplest choice is the identity, which adds the same $\lambda$ to every diagonal entry of $J^\top J$. But our parameters live on very different scales, with $v_0$ around 0.02 and $\kappa$ around 5, so the same $\lambda$ would damp some far more than others purely because of their units. The usual choice is the diagonal of $J^\top J$, whose entries are the curvature of the error when each parameter moves alone; the damping then scales with each parameter's own curvature, and the method behaves the same in any units.

In Python, `scipy.optimize.least_squares` does this for us. Its `trf` method is a trust region variant of the same idea that also respects bounds, which keeps $\rho$ inside $(-1, 1)$ and the other parameters positive. We supply only the residuals. Since we fit implied vols, the discount factor cancels between the Heston and Black prices, so we price on a unit forward with zero rate:

```python
import numpy as np
from scipy.optimize import least_squares

def residuals(p, quotes):
    v0, kappa, theta, xi, rho = p
    out = []
    for K, T, vol_mkt in quotes:                     # forward moneyness, maturity, market vol
        c = heston_call(1.0, K, T, 0.0, v0, kappa, theta, xi, rho)   # unit forward: S0 = 1, r = 0
        out.append(implied_vol(c, K, T) - vol_mkt)
    return np.array(out)

p0 = [0.0195, 2.4, 0.0332, 0.8, -0.7]
lower = [1e-4, 1e-3, 1e-4, 1e-2, -0.999]
upper = [1.0, 30.0, 1.0, 6.0, 0.999]
fit = least_squares(residuals, p0, args=(quotes,), bounds=(lower, upper),
                    method="trf", x_scale="jac")
```

<span id="calibrated-parameters"></span>

From the good start, $p = (0.0195, 2.4, 0.0332, 0.8, -0.7)$, it settles in 9 iterations, and from the bad one, $p = (0.04, 1.0, 0.04, 0.5, -0.5)$, also in 9. Both land on the same point:

$$v_0 = 0.0211, \quad \kappa = 5.36, \quad \theta = 0.0366, \quad \xi = 0.784, \quad \rho = -0.780,$$

with an RMSE of 0.35 vol points.

## Quality of the Fit

The RMSE is an average over 133 quotes, and an average can hide where the misses are. The residuals across the grid show them:

{{< heston_fit_residuals >}}

Most of the surface is fitted closely: 81% of the quotes are within a quarter of a vol point, and 91% within half. At first sight the misses are of two kinds, the skew across maturities and the short end near the money, but both trace back to the same model limitation: Heston's short dated smile is flatter than the market's.

### The Short Dated Skew

In the short dated put wing Heston is too low, by 2.40 vol points at one week and 95% moneyness, and 1.60 at three weeks and 90% moneyness. From two to six months the deep put wing comes out up to a vol point too high, and beyond two years the smiles are too flat, with Heston below the market in the put wing. This is consistent with the [skew discussion]({{< ref "heston.md#skew-across-maturities" >}}) of the previous article. The model has a single product $\rho\xi$ to set the skew at every maturity, and at the short end its skew levels off at roughly $\rho\xi/(4\sigma_0)$, while the market's keeps getting steeper as the maturity shrinks. To narrow the short dated misses, the fit raises the size of $\rho\xi$, which steepens every smile, so it overstates the skew in the middle maturities. At the long end the model's skew still fades faster than the market's, and the long dated smiles come out too flat.

The short dated skew being too flat does not only show up as misses in the wings; it also pushes the near the money vol too high at the short end, by 0.51 vol points at the one week at the money quote. At short maturities the at the money vol is close to $\sqrt{v_0}$, and our initial guess of 0.0195 would match the one week quote. But with a smile flatter than the market's, matching the at the money quote leaves the quotes on either side too low. Raising $v_0$ to 0.0211 lifts the whole smile, bringing those quotes closer to the market at the cost of overshooting at the money. Since the total squared error comes out lower, the fit settles on the higher $v_0$.

### The Cost of Fitting the Short Dated Deep Wings

Recall that before running the calibration, we excluded the 21 short dated quotes lying more than 2.5 standard deviations from the forward, since strikes there are sparse and few of those quotes come from actual trades. Even if they were all reliable, including them would not fix the short dated skew. The flat short dated smile is a property of the model, not of the data, and adding the wings in fact makes the fit worse. Since Heston cannot reach the steep short dated wings, those quotes are missed by many vol points. Least squares weighs each miss by its square, so a handful of large misses outweighs the many small ones elsewhere. The optimizer then shifts the parameters to shrink those few misses, at the expense of the quotes it could otherwise fit well, and the parameters end up set by the quotes the model fits worst. Starting both fits from the same initial guess:

| Quotes fitted | $v_0$ | $\kappa$ | $\theta$ | $\xi$ | $\rho$ | RMSE on the 133 quotes (vol points) |
|---|---|---|---|---|---|---|
| 133, deep wings excluded | 0.0211 | 5.36 | 0.0366 | 0.78 | −0.780 | 0.35 |
| 154, all quotes | 0.0250 | 2.82 | 0.0433 | 0.84 | −0.741 | 0.90 |

The near the money issue at the short end gets worse. To lift the even steeper deep wings, the fit raises $v_0$ further, to 0.0250, and the one week at the money vol now comes out 1.67 vol points too high, against 0.51 without the deep wings. So even with perfect data, the short dated wings are worth cutting or downweighting.

### Fixing the Short End

What could drive the steep short end skew seen in the market? In a diffusion with a modest vol, such as the one week at the money vol of about 14% here, the price cannot move far in a week: one standard deviation is about $0.14\sqrt{1/52} \approx 2\%$. Short dated out of the money puts therefore have little value. But the market does not move as a pure diffusion. Prices also jump, as on crash days and overnight gaps, so a sharp drop can happen even within a week. Once we price that possibility, short dated puts are worth much more, which fits the steep short end skew we see in the market. One way to improve Heston is to add jumps to the price, as in the Bates model, so that the jumps steepen the short end skew and $\rho\xi$ no longer has to stretch across all maturities. Another route is local stochastic vol, which multiplies the Heston vol by a leverage function built from the vanilla surface, so that the vanillas are matched by construction. Jumps change the dynamics to explain the steep short end, while local stochastic vol fits it without saying where it comes from. We will cover both models in future articles.

## Stability of the Parameters

Having examined the misfits in the previous section, which tell us where the model's prices should not be trusted, we now turn to stability. It tells us whether the parameters themselves can be trusted, that is, whether a small move in the quotes leads to a small move in the parameters. If not, exotic prices and hedges shift on noise rather than on real market moves.

Which model parameters can we expect to be stable? A natural place to start is to ask what feature of the surface each one controls. Three of the five have a clear counterpart:

- $v_0$: a higher short dated vol points to a higher $v_0$.
- $\theta$: a higher long dated vol points to a higher $\theta$.
- $\rho$: a steeper skew across maturities points to a more negative $\rho$.

<a id="why-kappa-xi-unstable"></a>
### Why κ and ξ Are Unstable {#why-kappa-xi-unstable}

$\xi$ and $\kappa$ have no direct counterpart on the surface. They both act on how far the variance can move away from $\theta$, in opposite directions: $\xi$ lets the variance wander and $\kappa$ pulls it back. To see how well the market quotes determine them, we first need to know how option prices depend on these two parameters. As discussed in [what sets the forward smile]({{< ref "heston.md#forward-smile-curvature" >}}) in the previous article, we assume $\rho = 0$ as a simplification, so that, given the variance path, the price is a Black-Scholes price with the average variance over the option's life, $\bar V_T = \frac1T\int_0^T v_t\,dt$:

$$C = E\left[C_{BS}\left(\bar V_T\right)\right] \approx C_{BS}\left(E[\bar V_T]\right) + \tfrac12\,\frac{\partial^2 C_{BS}}{\partial V^2}\,\operatorname{Var}(\bar V_T),$$

where we write $C_{BS}$ as a function of the variance $V$ and expand around the mean. At the money the Black-Scholes price is about $0.4\,\sigma\sqrt{T}F$. As a function of the variance $V$, this price is only slightly curved, so the second term is small and the price is driven by the mean. Away from the money the price is convex, so the variance of $\bar V_T$ also lifts the wings, which is the curvature of the smile. Both moments have closed forms, derived in the [appendix](#appendix-mean-and-variance-of-the-average-variance):

$$E[\bar V_T] = \theta + (v_0 - \theta)\,\frac{1 - e^{-\kappa T}}{\kappa T},$$

$$\operatorname{Var}(\bar V_T) = \frac{\xi^2}{\kappa}\,\Psi(\kappa T),$$

$$\Psi(y) = \frac{\theta\left[y - 2\left(1 - e^{-y}\right) + \tfrac12\left(1 - e^{-2y}\right)\right] + (v_0 - \theta)\left(1 - 2y\,e^{-y} - e^{-2y}\right)}{y^2}.$$

The two moments show how each parameter moves the option price, and so how well the quotes can pin it down:

- **$\xi$** does not enter the mean, and it shows up only through the curvature, in the factor $\xi^2/\kappa$ common to every maturity, so through this factor alone the quotes cannot tell $\xi$ and $\kappa$ apart.
- **$\kappa$** enters both moments. In the mean, it sets how fast the at the money term structure moves from $v_0$ to $\theta$. If $v_0$ and $\theta$ were known, any at the money quote would give $\kappa$ directly. But all five parameters are fitted together, so a change in $\kappa$ can be largely offset by a change in the gap $\theta - v_0$, and the mean alone does not pin $\kappa$ down firmly. In the variance, $\kappa$ appears in the factor $\xi^2/\kappa$ and also on its own through $\Psi(\kappa T)$. $\Psi$ peaks near $\kappa T \approx 2.5$ and is nearly flat around it, so a quote there barely notices an increase in $\kappa$ as long as we raise $\xi$ to keep $\xi^2/\kappa$ fixed: for the six month expiry, moving $\kappa$ anywhere from 2.5 to 8 changes $\Psi$ by at most about 15%. Further from the peak the same move changes $\Psi$ much more, but at the short end the model already misfits, and at the long end the smiles are nearly flat, so the change is small in vol points. In both the mean and the variance, $\kappa$ works together with other parameters rather than on its own.

{{< psi_maturity >}}

A concrete example confirms that $\kappa$ and $\xi$ are hard to pin down separately. We fix $\kappa$ at three values and refit the other four parameters. Although $\kappa$ more than triples from 2.5 to 8, $\xi$ rises to keep $\xi^2/\kappa$ roughly stable, and the RMSE stays between 0.35 and 0.52 vol points:

| $\kappa$ | $\xi$ | $\xi^2/\kappa$ | RMSE (vol points) |
|---|---|---|---|
| 2.50 | 0.59 | 0.139 | 0.52 |
| 5.36 | 0.78 | 0.115 | 0.35 |
| 8.00 | 0.95 | 0.113 | 0.40 |

### Impact on the Forward Skew

Since the vanillas cannot distinguish $\kappa = 2.5$ from $\kappa = 8$ in our example, one could argue that it does not matter which we pick. That holds for the options we fitted, but the reason to calibrate Heston is to price exotics, and a main reason to choose it over local vol is the forward skew. As we saw in the [comparison with local vol]({{< ref "heston.md#comparison-with-local-vol-forward-smiles" >}}) in the previous article, local vol matches today's surface but produces a forward skew that is too flat, a problem Heston can resolve. So let us look at what the different parameter sets imply for the forward skew. To measure it, we price forward starting calls near the money and solve for their implied vols. Each call has its strike set in one year as a percentage of the spot on that date, and expires a year later; we covered their pricing under Heston in the [previous article]({{< ref "heston.md#pricing-a-forward-starting-option" >}}). The table shows the implied vols under each parameter set, at moneyness 95%, 100% and 105%:

| $\kappa$ | 95% | 100% | 105% | Skew |
|---|---|---|---|---|
| 2.50 | 19.26 | 17.92 | 16.68 | 2.58 |
| 5.36 | 18.59 | 17.47 | 16.40 | 2.18 |
| 8.00 | 18.30 | 17.28 | 16.32 | 1.98 |

Skew here is the 95% vol minus the 105% vol, in vol points. Although the vol at each moneyness changes by only 2% to 5% in relative terms, the forward skew ranges from 1.98 to 2.58, a difference of more than a quarter of its level. Products whose value depends on the forward skew can therefore vary noticeably in price depending on which parameter set we pick. A forward starting digital is one example: as we explained in the [previous article]({{< ref "heston.md#digital-options-and-skew" >}}), a digital option is a skew product, and a forward starting one depends on the forward skew in the same way.

### Keeping the Parameters Stable

If small moves in the quotes shift the parameters noticeably from one calibration to the next, the exotic prices and hedges computed from them become unstable too, so we want the calibration to keep the parameters stable. A natural fix is to add a penalty for moving away from the previous calibration's parameters:

$$f_\mu(p) = \frac{1}{2}\sum_i r_i(p)^2 + \frac{\mu}{2}\sum_j \left(z_j - z_j^{\text{prev}}\right)^2,$$

where $z = (\log v_0, \log\kappa, \log\theta, \log\xi, \rho)$ measures the move in each positive parameter in relative terms, and $\mu > 0$ sets the strength of the penalty. This is Tikhonov regularization.

Two questions follow immediately. First, how do we know the penalty stabilizes only $\kappa$ and $\xi$, the parameters the quotes cannot pin down, and still lets $v_0$, $\theta$ and $\rho$ follow the market? Second, how large should $\mu$ be? To answer both, we go back to how Gauss-Newton fits the parameters.

Each Gauss-Newton step solves $(J^\top J)\,\Delta p = -J^\top r$, where the Jacobian matrix $J$ collects the sensitivities of the residuals to the parameters. The parameters live on very different scales, with $v_0$ around 0.02 and $\kappa$ around 5, so from here on we measure them in the same log coordinates $z$ as in the penalty: $J$ holds the sensitivities to $z$. A small move $\delta$ in the parameters changes residual $i$ from $r_i$ to about $r_i + (J\delta)_i$, so near the minimum $z^*$ the error becomes

$$f(z^* + \delta) \approx \tfrac12\sum_i \left(r_i + (J\delta)_i\right)^2 = f(z^*) + \sum_i r_i\,(J\delta)_i + \tfrac12\sum_i (J\delta)_i^2.$$

The middle term is the slope of the error times the move, and at the minimum the slope is zero, so the error rises by

$$f(z^* + \delta) - f(z^*) \approx \tfrac12\sum_i (J\delta)_i^2 = \tfrac12\,\delta^\top J^\top J\,\delta.$$

If some move $\delta$ barely raises the error, the quotes can barely tell the shifted parameters $z^* + \delta$ from $z^*$, and the next calibration may land anywhere along that move. For example, raising $\kappa$ by 10% while raising $\xi$ by about 5% leaves $\xi^2/\kappa$ nearly unchanged, so the quotes barely notice: $\kappa$ and $\xi$ can wander from one calibration to the next while $\xi^2/\kappa$ stays put. The question therefore becomes which moves $\delta$ make $\delta^\top J^\top J\,\delta$ small. We can always shrink $\delta$ to make the error change small, so the useful comparison is to fix the size, say length one (a unit vector), and see which unit vector has the smallest impact on the error. The residuals $r_i$ do not appear in $\tfrac12\,\delta^\top J^\top J\,\delta$, only the sensitivities in $J$, so the answer depends only on the matrix $J^\top J$. At the parameters we fitted in the calibration section, with rows and columns in the order $(\log v_0, \log\kappa, \log\theta, \log\xi, \rho)$, it is

$$J^\top J = \begin{pmatrix} 0.120 & 0.039 & 0.121 & -0.029 & 0.095 \\ 0.039 & 0.055 & 0.149 & -0.059 & 0.096 \\ 0.121 & 0.149 & 0.573 & -0.130 & 0.213 \\ -0.029 & -0.059 & -0.130 & 0.086 & -0.135 \\ 0.095 & 0.096 & 0.213 & -0.135 & 0.642 \end{pmatrix}.$$

Given $J^\top J$, we look for the unit vector $\delta$ that makes $\delta^\top J^\top J\,\delta$ as small as possible. Moving $\kappa$ alone, $\delta = (0, 1, 0, 0, 0)$, picks out its diagonal entry and gives 0.055; moving $\xi$ alone gives its diagonal entry, 0.086. Neither is very small. From [Why $\kappa$ and $\xi$ Are Unstable](#why-kappa-xi-unstable) we know the quotes mostly see $\xi^2/\kappa$, so a move that keeps it fixed should do better. Indeed, raising $\log\kappa$ and $\log\xi$ together, with $\log\xi$ rising half as much, gives a smaller change, 0.014. But how do we find the combination that gives the smallest value possible? With five parameters there are endless mixes to try.

The difficulty is the matrix in the middle: $\delta^\top J^\top J\,\delta$ mixes all 25 entries. It would be simple if $J^\top J$ acted on $\delta$ like a scalar. Readers familiar with linear algebra will know how to get there: decompose $J^\top J$ into its eigenvectors, and along each eigenvector the matrix acts exactly as a scalar. In plain terms, an eigenvector is a move that the matrix only stretches, without changing its direction,

$$J^\top J\,e = \lambda\,e,$$

where the stretch factor $\lambda$ is the eigenvalue. Along a unit eigenvector the matrix reduces to that number, $e^\top J^\top J\,e = \lambda$, so moving a distance $t$ along it raises the error by $\tfrac12\lambda t^2$. Along each eigenvector the error is a parabola, and its eigenvalue sets how quickly that parabola rises: a large one means the quotes notice the move, a small one that they barely do. Because $J^\top J$ is symmetric, it has five orthogonal eigenvectors, a standard result known as the spectral theorem, and any move can be written as a weighted sum of them, $\delta = a_1 e_1 + \dots + a_5 e_5$. The matrix acts on each term as a scalar, and the terms do not interact, so

$$\delta^\top J^\top J\,\delta = \lambda_1 a_1^2 + \lambda_2 a_2^2 + \dots + \lambda_5 a_5^2, \qquad a_1^2 + \dots + a_5^2 = 1.$$

Since each $a_k^2$ is non-negative and they sum to one, the smallest possible value is the smallest eigenvalue, reached when the whole move lies along its eigenvector. For the matrix above, the eigenvalues are

$$0.936, \quad 0.400, \quad 0.088, \quad 0.046, \quad 0.0036.$$

The steepest direction is about 260 times as curved as the flattest. The smallest eigenvalue, 0.0036, corresponds to the eigenvector

$$(-0.07,\ 0.89,\ -0.12,\ 0.43,\ 0.01),$$

with entries in the order $(\log v_0, \log\kappa, \log\theta, \log\xi, \rho)$. It is mostly $\kappa$ and $\xi$ rising together, with $\xi$ moving about half as much as $\kappa$ in log terms, which keeps $\xi^2/\kappa$ nearly fixed: the combination we identified above.

We now incorporate the penalty term and return to the first question: does it hold back only $\kappa$ and $\xi$, and let the other three parameters move with the market? Write $r$ for the residuals of the new quotes at the previous calibration's parameters, and $m$ for the move from those parameters to the new fit with the penalty. We first solve for $m$.

The penalized calibration picks the $m$ that minimizes fit error plus penalty. As in the expansion above, a move $m$ changes the residuals to about $r + Jm$, so the fit error is $\tfrac12\,(r + Jm)^\top(r + Jm)$, and the penalty is $\tfrac{\mu}{2}\,m^\top m$. Setting the slope of their sum to zero gives

$$\left(J^\top J + \mu I\right)m = -J^\top r.$$

With $\mu = 0$ this is the plain Gauss-Newton step, so to compare, write $d$ for the move the new quotes alone would make, $J^\top J\,d = -J^\top r$. Substituting,

$$\left(J^\top J + \mu I\right)m = J^\top J\,d.$$

Split both moves along the eigenvectors, $d = \sum_k c_k e_k$ and $m = \sum_k b_k e_k$. Since $J^\top J + \mu I$ stretches $e_k$ by $\lambda_k + \mu$ and $J^\top J$ by $\lambda_k$, matching the two sides term by term gives $(\lambda_k + \mu)\,b_k = \lambda_k c_k$, so

$$m = \sum_k \frac{\lambda_k}{\lambda_k + \mu}\,c_k\,e_k.$$

Along each eigenvector, the penalty keeps a share $\lambda_k/(\lambda_k + \mu)$ of the market's move. Where $\lambda_k$ is large next to $\mu$, the share is close to one and the new quotes decide; where it is small, the share is close to zero and the previous calibration decides.

This answers the first question. The penalty has the same strength in every direction, but it has a noticeable effect only where the quotes' own curvature is small, which is along the flattest eigenvector, mostly $\kappa$ and $\xi$ with small entries for $v_0$, $\theta$ and $\rho$.

That leaves the second question: how large should $\mu$ be? It should be large next to the smallest eigenvalue, so that the flat direction is held, and small next to the others, so that they still follow the market; here that puts it between 0.0036 and 0.046. With $\mu = 0.01$, the shares are

| Eigenvalue | 0.936 | 0.400 | 0.088 | 0.046 | 0.0036 |
|---|---|---|---|---|---|
| Share of the market's move kept | 0.99 | 0.98 | 0.90 | 0.82 | 0.26 |

Along the four steeper eigenvectors the new fit keeps 82% or more of the market's move, so $v_0$, $\theta$, $\rho$ and $\xi^2/\kappa$ still follow the quotes. Along the flattest, only about a quarter goes through, so $\kappa$ and $\xi$ move far less from one calibration to the next. And since the quotes barely notice moves along the flattest eigenvector, holding them back costs little in fit.

We have shown that adding the penalty to the Gauss-Newton step adds stability at little cost to the fit. The same penalty carries over to the Levenberg-Marquardt method we used for better convergence. At the current parameters $z$, the penalized step solves

$$\left(J^\top J + \mu I + \lambda D\right)\Delta z = -J^\top r - \mu\left(z - z^{\text{prev}}\right),$$

where the extra term on the right is the penalty's pull back from the distance already travelled since the previous parameters. It did not appear in the analysis of $m$ because that step started at the previous parameters, where $z = z^{\text{prev}}$ and the term is zero. With `least_squares`, there is no need to code this: appending five entries $\sqrt{\mu}\,(z_j - z_j^{\text{prev}})$ to the residual vector makes their squares sum to the penalty, and the solver handles the rest.

```python
def to_z(p):
    return np.r_[np.log(p[:4]), p[4]]               # log v0, log kappa, log theta, log xi, rho

def penalized_residuals(p, quotes, p_prev, mu):
    penalty = np.sqrt(mu) * (to_z(p) - to_z(p_prev))  # squares sum to the penalty term
    return np.r_[residuals(p, quotes), penalty]

p_prev = fit.x                                      # previous calibration
fit_new = least_squares(penalized_residuals, p_prev, args=(new_quotes, p_prev, 0.01),
                        bounds=(lower, upper), method="trf", x_scale="jac")
```

## Appendix: Mean and Variance of the Average Variance

**Step 1: solve for the variance path.** Multiply the variance dynamics $dv_t = \kappa(\theta - v_t)\,dt + \xi\sqrt{v_t}\,dW_t$ by $e^{\kappa t}$. By the product rule, $d(e^{\kappa t}v_t) = \kappa\theta e^{\kappa t}\,dt + e^{\kappa t}\xi\sqrt{v_t}\,dW_t$, and integrating from 0 to $t$,

$$v_t = \theta + (v_0 - \theta)\,e^{-\kappa t} + \int_0^t e^{-\kappa(t-s)}\,\xi\sqrt{v_s}\,dW_s.$$

The first two terms are the mean path. The last term adds up the shocks before $t$, each shrunk by $e^{-\kappa(t-s)}$ for the time it has had to decay.

**Step 2: integrate over the option's life.** Integrating $v_t$ from 0 to $T$ and swapping the order of the two integrals in the shock term,

$$\int_0^T v_t\,dt = \text{mean path} + \int_0^T w(s)\,\xi\sqrt{v_s}\,dW_s, \qquad w(s) = \int_s^T e^{-\kappa(t-s)}\,dt = \frac{1 - e^{-\kappa(T-s)}}{\kappa}.$$

$w(s)$ is how much a shock at time $s$ adds to the integrated variance: close to $T - s$ for a shock near expiry, and at most $1/\kappa$ for an early shock in a long option, since it dies out.

The mean follows directly: the shock term has mean zero, so $E[v_t] = \theta + (v_0 - \theta)e^{-\kappa t}$, and averaging over $[0, T]$ gives $E[\bar V_T]$ in the text.

**Step 3: take the variance.** The mean path is not random. Shocks at different times are independent, so their variances add, and each contributes its weight squared times its own variance, $\xi^2 E[v_s]\,ds$:

$$\operatorname{Var}\left(\int_0^T v_t\,dt\right) = \xi^2\int_0^T w(s)^2\,E[v_s]\,ds.$$

**Step 4: evaluate the integral.** Substituting $E[v_s] = \theta + (v_0 - \theta)e^{-\kappa s}$ splits the integral in two,

$$\operatorname{Var}\left(\int_0^T v_t\,dt\right) = \frac{\xi^2}{\kappa^2}\left[\theta\int_0^T\left(1 - e^{-\kappa(T-s)}\right)^2 ds + (v_0 - \theta)\int_0^T e^{-\kappa s}\left(1 - e^{-\kappa(T-s)}\right)^2 ds\right].$$

Expanding the squares and integrating term by term, with $y = \kappa T$,

$$\int_0^T\left(1 - e^{-\kappa(T-s)}\right)^2 ds = \frac{y - 2\left(1 - e^{-y}\right) + \tfrac12\left(1 - e^{-2y}\right)}{\kappa}, \qquad \int_0^T e^{-\kappa s}\left(1 - e^{-\kappa(T-s)}\right)^2 ds = \frac{1 - 2y\,e^{-y} - e^{-2y}}{\kappa}.$$

**Step 5: divide by $T^2$** for the average $\bar V_T$. Writing $\kappa^2 \cdot \kappa\,T^2 = \kappa\,y^2$ pulls out the factor $\xi^2/\kappa$ and leaves functions of $y = \kappa T$ alone, which gives the formula in the text.


[^data]: Readers who want real market data without a data license can view end of day settlement prices for E-mini S&P 500 options on the [CME Group website](https://www.cmegroup.com/markets/equities/sp/e-mini-sandp500.settlements.options.html). CME's [data terms of use](https://www.cmegroup.com/trading/market-data-explanation-disclaimer.html) allow this for personal, non-commercial use only. Publishing or redistributing the data, or anything derived from it such as implied vols or fitted parameters, requires CME's written permission, so read the terms before using the data beyond your own study.

## References

Albrecher, H., Mayer, P., Schoutens, W., and Tistaert, J. (2007). The little Heston trap. *Wilmott Magazine*, January, 83-92.

Bates, D. S. (1996). Jumps and stochastic volatility: Exchange rate processes implicit in Deutsche Mark options. *Review of Financial Studies*, 9(1), 69-107.

Heston, S. L. (1993). A closed-form solution for options with stochastic volatility with applications to bond and currency options. *Review of Financial Studies*, 6(2), 327-343.

Levenberg, K. (1944). A method for the solution of certain non-linear problems in least squares. *Quarterly of Applied Mathematics*, 2(2), 164-168.

Marquardt, D. W. (1963). An algorithm for least-squares estimation of nonlinear parameters. *Journal of the Society for Industrial and Applied Mathematics*, 11(2), 431-441.
