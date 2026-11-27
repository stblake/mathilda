# Number Theory

32 built-in function(s) in this category.

- [`ChineseRemainder`](ChineseRemainder.md) — ChineseRemainder[{r1, r2, ...}, {m1, m2, ...}]  _(Stable)_
- [`ContinuedFraction`](ContinuedFraction.md) — ContinuedFraction[x, n] gives the first n terms of the continued-fraction expansion of x, the list {a1, a2, ...} standing for a1 + 1/(a2 + 1/(a3 + ...)); truncating it gives the convergents, the best rational approximations to x.  _(Stable)_
- [`CoprimeQ`](CoprimeQ.md) — CoprimeQ[n1, n2, ...] yields True if the ni are pairwise relatively prime, else False.  _(Stable)_
- [`DirichletCharacter`](DirichletCharacter.md) — DirichletCharacter[k, j, n]  _(Stable)_
- [`Divisible`](Divisible.md) — Divisible[n, m] yields True if n is an integer multiple of m (m | n), else False.  _(Stable)_
- [`DivisorSigma`](DivisorSigma.md) — DivisorSigma[k, n]  _(Stable)_
- [`Divisors`](Divisors.md) — Divisors[n] gives the ascending list of the positive integers dividing n (the sign of n  _(Stable)_
- [`EulerPhi`](EulerPhi.md) — EulerPhi[n] gives the Euler totient phi(n): the number of 1 <= k <= n coprime to n,  _(Stable)_
- [`ExtendedGCD`](ExtendedGCD.md) — ExtendedGCD[n1, n2, ...] gives the extended GCD {g, {r1, r2, ...}}: g == GCD[n1, n2, ...] and  _(Stable)_
- [`FactorInteger`](FactorInteger.md) — FactorInteger[n] gives a list of the prime factors of the integer n, together  _(Stable)_
- [`FromContinuedFraction`](FromContinuedFraction.md) — FromContinuedFraction[{a1, a2, ..., an}] reconstructs a1 + 1/(a2 + 1/(a3 + ... + 1/an)), the convergent of a continued fraction, in nested (un-expanded) form; the inverse of ContinuedFraction.  _(Stable)_
- [`GCD`](GCD.md) — GCD[n1, n2, ...] gives the greatest common divisor of the ni.  _(Stable)_
- [`IntegerPartitions`](IntegerPartitions.md) — IntegerPartitions[n]  _(Stable)_
- [`JacobiSymbol`](JacobiSymbol.md) — JacobiSymbol[n, m] gives the Jacobi symbol (n/m); for prime m it is the Legendre symbol, +-1 according to whether n is a quadratic residue modulo m (Euler's criterion) and 0 when m divides n, and it satisfies the law of quadratic reciprocity.  _(Stable)_
- [`LCM`](LCM.md) — LCM[n1, n2, ...] gives the least common multiple of the ni.  _(Stable)_
- [`LiouvilleLambda`](LiouvilleLambda.md) — LiouvilleLambda[n] gives the Liouville function lambda(n) = (-1)^Omega(n), where Omega(n) counts the prime factors of n with multiplicity. Completely multiplicative. A non-real Gaussian-integer argument, or GaussianIntegers -> True, is handled over Z[i].  _(Stable)_
- [`MangoldtLambda`](MangoldtLambda.md) — MangoldtLambda[n]  _(Stable)_
- [`MoebiusMu`](MoebiusMu.md) — MoebiusMu[n] gives the Moebius function mu(n).  _(Stable)_
- [`MultiplicativeOrder`](MultiplicativeOrder.md) — MultiplicativeOrder[k, n] gives the smallest m >= 1 with k^m == 1 (mod n).  _(Stable)_
- [`NextPrime`](NextPrime.md) — NextPrime[x] gives the smallest prime above x.  _(Stable)_
- [`PartitionsP`](PartitionsP.md) — PartitionsP[n]  _(Stable)_
- [`PartitionsQ`](PartitionsQ.md) — PartitionsQ[n]  _(Stable)_
- [`PowerMod`](PowerMod.md) — PowerMod[a, b, m] gives a^b mod m, by square-and-multiply.  _(Stable)_
- [`Prime`](Prime.md) — Prime[n] gives the n-th prime.  _(Stable)_
- [`PrimeNu`](PrimeNu.md) — PrimeNu[n] gives nu(n), the number of distinct prime factors of n.  _(Stable)_
- [`PrimeOmega`](PrimeOmega.md) — PrimeOmega[n] gives Omega(n), the number of prime factors of n counted with multiplicity.  _(Stable)_
- [`PrimePi`](PrimePi.md) — PrimePi[x] gives the number of primes p <= x, for any real x.  _(Stable)_
- [`PrimePowerQ`](PrimePowerQ.md) — PrimePowerQ[expr]  _(Stable)_
- [`PrimeQ`](PrimeQ.md) — PrimeQ[n] gives True if n is a prime integer (the sign is ignored), and False otherwise.  _(Stable)_
- [`PrimitiveRoot`](PrimitiveRoot.md) — PrimitiveRoot[n] gives the smallest primitive root of n: a generator of the unit  _(Stable)_
- [`PrimitiveRootList`](PrimitiveRootList.md) — PrimitiveRootList[n] gives the sorted list of the primitive roots of n in  _(Stable)_
- [`SquareFreeQ`](SquareFreeQ.md) — SquareFreeQ[expr] gives True if expr is a square-free number or polynomial -- no prime  _(Stable)_
