# Statistics

29 built-in function(s) in this category.

- [`BetaDistribution`](BetaDistribution.md) — BetaDistribution[a, b] represents the beta distribution on [0, 1] with shape parameters a, b > 0: PDF x^(a-1) (1-x)^(b-1)/Beta[a, b], CDF BetaRegularized[x, a, b], Quantile InverseBetaRegularized[q, a, b], Mean a/(a+b), Variance a b/((a+b)^2 (1+a+b)). Supported by PDF, CDF, Quantile, InverseCDF, Mean, Median, Variance and RandomVariate.  _(Stable)_
- [`BinCounts`](BinCounts.md) — BinCounts[data]  _(Stable)_
- [`BinomialDistribution`](BinomialDistribution.md) — BinomialDistribution[n, p] represents the binomial distribution of the number of successes in n >= 0 trials of probability p: PDF Binomial[n, k] p^k (1-p)^(n-k), Mean n p, Variance n p (1-p). Supported by PDF, CDF (a step function), Quantile (least k with CDF >= q) and InverseCDF.  _(Stable)_
- [`CentralMoment`](CentralMoment.md) — CentralMoment[data, r]  _(Stable)_
- [`ChiSquareDistribution`](ChiSquareDistribution.md) — ChiSquareDistribution[nu] represents the chi-square distribution with nu > 0 degrees of freedom: PDF x^(nu/2-1) E^(-x/2)/(2^(nu/2) Gamma[nu/2]) for x > 0, CDF GammaRegularized[nu/2, 0, x/2], Mean nu, Variance 2 nu. Quantile and InverseCDF give 2 InverseGammaRegularized[nu/2, 0, q].  _(Stable)_
- [`Commonest`](Commonest.md) — Commonest[list] gives a list of the elements that are the most common in list.  _(Stable)_
- [`Correlation`](Correlation.md) — Correlation[v, w]  _(Stable)_
- [`Covariance`](Covariance.md) — Covariance[v, w]  _(Stable)_
- [`ErlangDistribution`](ErlangDistribution.md) — ErlangDistribution[k, l] represents the Erlang distribution with integer shape k > 0 and rate l > 0 (GammaDistribution[k, 1/l]): CDF GammaRegularized[k, 0, l x], Quantile InverseGammaRegularized[k, 0, q]/l, Mean k/l, Variance k/l^2.  _(Stable)_
- [`ExponentialMovingAverage`](ExponentialMovingAverage.md) — ExponentialMovingAverage[list, alpha]  _(Stable)_
- [`FRatioDistribution`](FRatioDistribution.md) — FRatioDistribution[n, m] represents the F-ratio distribution with n, m > 0 degrees of freedom: CDF BetaRegularized[n x/(m + n x), n/2, m/2], Quantile m (-1 + 1/InverseBetaRegularized[1, -q, m/2, n/2])/n.  _(Stable)_
- [`GammaDistribution`](GammaDistribution.md) — GammaDistribution[a, b] represents the gamma distribution with shape a > 0 and scale b > 0: PDF x^(a-1) E^(-x/b)/(b^a Gamma[a]) for x > 0, CDF GammaRegularized[a, 0, x/b], Quantile b InverseGammaRegularized[a, 0, q], Mean a b, Variance a b^2. Supported by PDF, CDF, Quantile, InverseCDF, Mean, Median, Variance and RandomVariate.  _(Stable)_
- [`GeometricMean`](GeometricMean.md) — GeometricMean[list]  _(Stable)_
- [`HarmonicMean`](HarmonicMean.md) — HarmonicMean[list]  _(Stable)_
- [`InterquartileRange`](InterquartileRange.md) — InterquartileRange[data]  _(Stable)_
- [`Kurtosis`](Kurtosis.md) — Kurtosis[data]  _(Stable)_
- [`MeanDeviation`](MeanDeviation.md) — MeanDeviation[data]  _(Stable)_
- [`MedianDeviation`](MedianDeviation.md) — MedianDeviation[data]  _(Stable)_
- [`Moment`](Moment.md) — Moment[data, r]  _(Stable)_
- [`MovingAverage`](MovingAverage.md) — MovingAverage[list, r]  _(Stable)_
- [`MovingMedian`](MovingMedian.md) — MovingMedian[list, r]  _(Stable)_
- [`NormalDistribution`](NormalDistribution.md) — NormalDistribution[mu, sigma] represents a normal distribution; NormalDistribution[] is the standard normal. Unlike a fitted model it prints its parameters in full, because they are what the user specified rather than an implementation detail.  _(Stable)_
- [`PoissonDistribution`](PoissonDistribution.md) — PoissonDistribution[mu] represents the Poisson distribution with mean mu > 0: PDF E^-mu mu^k/k!, Mean and Variance mu. Supported by PDF, CDF (a step function), Quantile (least k with CDF >= q) and InverseCDF.  _(Stable)_
- [`Quantile`](Quantile.md) — Quantile[data,q]  _(Stable)_
- [`Quartiles`](Quartiles.md) — Quartiles[data]  _(Stable)_
- [`RootMeanSquare`](RootMeanSquare.md) — RootMeanSquare[list] gives the root mean square of values in list.  _(Stable)_
- [`Skewness`](Skewness.md) — Skewness[data]  _(Stable)_
- [`StudentTDistribution`](StudentTDistribution.md) — StudentTDistribution[n] represents Student's t distribution with n > 0 degrees of freedom: PDF (n/(n + x^2))^((n+1)/2)/(Sqrt[n] Beta[n/2, 1/2]), CDF through BetaRegularized, Quantile Sqrt[n] Sqrt[-1 + 1/InverseBetaRegularized[2 (1-q), n/2, 1/2]] above 1/2.  _(Stable)_
- [`UniformDistribution`](UniformDistribution.md) — UniformDistribution[{lo, hi}] represents a continuous uniform distribution; UniformDistribution[] is uniform on {0, 1}.  _(Stable)_
