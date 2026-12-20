# Trager: factored logands for answers machine arithmetic can evaluate

Source: `src/internal/trager/FactoredLogands.m` (with `Jacobian.m`,
`TragerLogTerms.m`, `LogToArcTan.m` and `Pipeline.m`).
Test: `tests/test_trager_factored_logands.c`.

## The problem

SI II, Chapter 15, integrates

    f = (4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4))

by the orbit construction (`tragerOrbitLogTerms`). The answer is exactly right
(`PossibleZeroQ` of the residual, no real jumps), but it is wrong in machine
arithmetic near the real poles x0 = ±(4/3)^(1/4):

| x0     | exact               | old machine | error  |
|--------|---------------------|-------------|--------|
| -1.084 | -1.0714002577143170 | -0.989194   | 8.2e-2 |
| -1.2   | -1.0716138139467035 | -1.04339    | 2.8e-2 |
| -1.5   | -1.1583038633158526 | -1.15400    | 4.3e-3 |
| -0.5   | -0.5666880545441989 | -0.566672   | 1.6e-5 |

Two independent causes were measured, one root at a time, on the raw `RootSum`
and on the presented answer.

1. **A zero of high order.** There is no frame over Q (no rational root of
   G = (1 + x^2)^3, and gcd(6, 4) = 2), so the orbit divisor is
   delta = m Delta(gamma) - kappa (x - c)_0. Its generator U, of order N = 3, has
   a zero of order m N = 12 at the place over x0 with residue gamma. At x = -1.2,
   0.13 from x0, U(gamma) is 2e-15 against monomials of 7e11. Machine arithmetic
   returns it with a relative error of 20.
2. **Cancelling constants.** The real form writes the small real residue by
   radicals: -249003 + 143762 Sqrt[3] = 0.088 is the difference of two numbers
   near 2.5e5. Products of such radicals cancel to exactly 0 in machine
   arithmetic, which gives an `ArcTanh` of 1/0.

## The method

**Factored generator (Miller).** N delta is reached by doubling and adding in the
Jacobian, on the reduced classes of `Jacobian.m`. The principal factor h of each
reduction is kept as its own logand:

    N delta + div(Prod h_k^(e_k)) = 0.

This is Miller's algorithm (V. S. Miller, "The Weil pairing, and its efficient
calculation", *J. Cryptology* 17 (2004) 235-261). The multiplicity N sits in the
exponents, and each factor vanishes simply on Delta(gamma).

**Frame.** Reduced classes need a place of degree 1 that is the only place over
t = Infinity. There are two characteristic-0 candidates:

- *A split frame over an ordinary point x = c.* Its base divisor (x - c)_0 has
  degree m, so delta keeps the coefficient m on Delta(gamma). That leaves the
  zero of order m N, which is exactly what the method is meant to remove.
  Rejected.
- *A root a of G of multiplicity prime to m, adjoined to the orbit field.* Take
  L = K(a) with K = Q(gamma). The place P_a is rational and totally ramified, so
  delta_L = Delta(gamma) - kappa P_a has coefficient 1 on Delta(gamma). The
  generator over K is the norm U = N_{L/K}(U_L). The places over the roots of G
  carry residue -kappa N_L times the trace of gamma over the orbit, which is 0.
  The orbit sum is therefore

      Sum_k (e_k/(d N_L)) RootSum[q, # Log[N(h_k)(#)] &],   d = [L : K] <= 2,

  and the caller verifies it exactly (`kauersResidual`). For a quadratic factor
  g = T^2 + g1 T + g0 of G and h = h0 + h1 a, the norm is
  N(h) = h0^2 - g1 h0 h1 + g0 h1^2. Taken.

  The frame's integral basis comes from G's squarefree decomposition over Q
  (`frameBasisFromRational`), because `FactorList` over Q reads the field's
  generator as a variable. A reduction over a number field divides by det(h) in
  F[t], not by its norm over Q (`jacReduceAdjugate`, `"ReduceByAdjugate"`). At
  [F : Q] = 16 a reduction took 30-70 s by the norm and now takes 0.2 s, with
  the same canonical form. The coordinates over K(a) are split as A + B a over
  K, with a kept as a symbol (`factoredFromFrame`), so that no `rc` over the
  degree-16 field is needed. One rc there took minutes.

**Normal form of each factor** (`normalizeLogand`). Without the following two
steps the factored form was no better than the single logand (2e-4 at
x = -1.084):

- The common factor over K of the logand's denominator and its numerator's
  coefficients is cancelled. The denominator over Q[x] is the norm of the
  denominator over K. For a conjugate gamma', it vanishes where the numerator
  does, which leaves a removable 0/0 at the real poles.
- Numerator and denominator are made monic over K. Log[c(gamma) u] - Log[u] is
  constant for c in K. The raw coefficients carried gamma^j times large
  integers, which gave a relative error of 1e-8 at the roots of modulus 1.

**Stable constants** (`stableConstants`). A constant sum of two terms that
cancels (|t1 + t2| < 1e-4 (|t1| + |t2|)) is written as (t1^2 - t2^2)/(t1 - t2),
innermost first, provided the numerator does not cancel in its turn.

## When it is used

`factoredAlternative`, in `TragerIntegrate`, follows these rules:

1. Only an answer from the orbit construction is considered, and only when it
   loses more than `"FactoredLogandsDigits"` (8) digits. E1 of SI II,
   `x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4)`, loses 7 digits, so it keeps an accuracy of
   1e-9. Its factored run costs 60 s and is rejected (no end steps), so it is
   not attempted.
2. `answerDigitsLost[f, F, x]` measures the loss. It compares machine and
   30-digit values at rational points 1/100 and 1/10 from each real pole and
   branch point of f, and at -3, -2, -1/2, 1/3, 3/2 and 5/2. A machine value
   that is not a number counts as 16 digits lost. The measure is deterministic
   and costs about 0.3 s.
3. The stable spelling of the constants is tried first. If it is enough, there
   is no second integration.
4. Otherwise, and only when the first run saw an orbit class that
   `factoredOrbitGroup` could change (`tragerFactorableSeen`), the integrand is
   integrated again in `tragerFactoredMode`. That answer is taken only if all of
   the following hold:
   - it loses at most the threshold;
   - it verifies;
   - it has no `RootSum` and no complex constant where the first had none
     (`x^2/((3 x^4 - 4) (x^2 + 1)^(1/4))` stayed a sum of three `RootSum`s:
     well conditioned, but not the real form);
   - it is real at as many sample points as the first (`answerRealPoints`);
   - it has no more real jumps (`RealJumps`) and no more jumps at the ends of
     the real domain (`EndpointJumps`) than the first;
   - its steps are certified (`StepCertificate`).

   The measure compares real parts only. Where f is real, an imaginary part of
   F is a constant of integration, and an `ArcTanh` of a real argument beyond 1
   takes its ±I Pi/2 from the sign of a zero that machine and 30-digit
   evaluation need not share.
5. Every other answer is unchanged. `"FactoredLogands" -> False` turns the whole
   mechanism off.

The presentation in factored mode works as follows:

- `combineLogs` merges only logarithms whose coefficients are equal up to sign,
  that is, the conjugate pairs that become `ArcTanh` and `ArcTan`. Factors whose
  exponents are rational multiples of each other are never merged.
- No integer multiples are offered to the `ArcTan` addition formula.
- Each pass of the presentation is kept only if it loses no digits that its
  input kept (`factoredPresentable`). On the example, `canonicalLogands` is
  rejected: it writes N/D as N D'/Norm(D), which has a removable 0/0 at the
  poles.

## Result on the example

| x0     | exact                | old machine | new machine | new error |
|--------|----------------------|-------------|-------------|-----------|
| -1.084 | -1.0824643816587892  | (8.2e-2 off) | -1.08246   | 1.6e-10   |
| -1.08  | -1.0920999884798508  | (9.4e-2 off) | -1.0921    | 8.4e-10   |
| -1.2   | -1.0826779378911758  | (2.8e-2 off) | -1.08268   | 1.4e-12   |
| -1.5   | -1.1693679872603249  | (4.3e-3 off) | -1.16937   | 8.9e-14   |
| -0.5   | -0.5777521784886712  | (1.6e-5 off) | -0.577752  | 6.3e-14   |
| 1.2    | 1.0826779378911758   | (2.8e-2 off) | 1.08268    | 1.4e-12   |

The exact values differ from the table above by a constant of integration. On a
grid of [-3, 3] with step 0.01, excluding points within 0.001 of the poles, the
largest error is 2e-9, at x = 1.07. The answer has 2511 leaves (3305 before) and
takes 56 s (20 s before). It verifies, has no real jumps, and its steps are
certified.

## Limits

- A frame root must be rational or a root of a quadratic factor of G whose
  multiplicity is prime to m. If there is none, the single logand is kept.
- Only orbit classes without symmetrisation are covered, over Q (no parameters,
  no algebraic constants). Scaled orbit groups are included.
- The measure flags answers it cannot repair. One is
  `-ArcTanh[2 Sqrt[3] Sqrt[3 + x^3]/(6 + x^3)]/(3 Sqrt[3]) - ...` for
  `(1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))`: its argument meets 1 to sixth order
  at x = 0, so it loses 12 digits there. Its residues are rational, so there is
  no orbit class to factor, and the answer is returned unchanged.
- The decision samples a fixed set of points. Conditioning that is lost only
  away from them is not seen.
