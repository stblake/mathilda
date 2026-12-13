# Worked-example catalogue for *Symbolic Integration II*

Integrals chosen as worked examples for *Symbolic Integration II: The
Integration of Algebraic Functions*. Each entry records the integrand, why it
is instructive, what Mathilda does with it today, and where it belongs in the
book. Keep entries reproducible: give the exact Mathilda input, and the
version at which the stated behaviour was observed.

---

## E1. A genus-1 integral whose real ArcTan winds around the origin

$$\int \frac{x^4\,(x^2-1)^{1/4}}{3x^4-4}\,dx$$

**Input.** `Integrate[(x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4), x, Method -> "Trager"]`

**Curve.** $y^4 = x^2 - 1$, genus 1 (`AlgebraicCurveGenus`). Real domain
$|x| \ge 1$. The integral is elementary.

**Why it is instructive.** It separates *computing* an elementary
antiderivative from *presenting* it as a real function that is continuous
wherever the integrand is.

- Trager's algorithm gives a correct antiderivative, verified by
  `PossibleZeroQ[D[F, x] - f]`. Its real form has 952 leaves and three
  ArcTans.
- That real form jumps at eight points: $x = \pm 1.0008, \pm 1.0066, \pm 1.946,
  \pm 8.750$, with jumps of 0.080 and 0.059. Each point is a place where an
  ArcTan argument passes through a pole. None of them is a singularity of the
  integrand.
- **The standard repairs fail, and the reasons are the lesson.**
  - *Rioboo's algorithm.* It turns $\arctan(P/Q)$ into ArcTans of polynomials
    for real rational functions, but it needs one variable. Here the
    arguments are not functions of any single monomial $x^i y^j$, and the
    curve has genus 1, so it has no rational parameter to pull back to. The
    cube-root cases of v0.7096 (see "Companion" below) work only because
    their curves are genus 0.
  - *The two-argument* $\operatorname{atan2}(p, q)$. It moves the cut to
    $\{p = 0, q < 0\}$. One of the three ArcTans winds all the way around 0
    on $x > 1.075$, so every direction of the cut is crossed.
  - *Searching for a combination.* With no time limit, a search over
    rotations and combinations reaches 2 remaining jumps in 14–36 s, and
    never reaches 0.
- **What would close it.** One of:
  - a decomposition of the winding ArcTan into pieces that do not wind;
  - an explicit piecewise-constant correction at the algebraic jump points.
    This is the Jeffrey–Rich "continuous antiderivative" approach, which
    gives a closed form that is not purely elementary.

**Status (v0.7097).** Still jumps. Mathilda's trace now always reports this,
as `JUMPS LEFT UNREPAIRED: 8 … at x = …`. Until v0.7096,
`docs/spec/builtins/calculus.md` cited this integral as an example of a
*successful* repair. The claim was false, and the adversarial review found it
(finding C04, 2026-12-13).

**Companion (solved).** The genus-0 cube-root integrals of the same finding:

| integrand | jump before v0.7096 |
|---|---|
| $x^{1/3}/(1+x)$ | at 2.549, of size $\pi\sqrt3/2$ |
| $(x^3+1)^{1/3}/x^2$ | — |
| $2/(x^{2/3}(3+x^2))$ | — |
| $3/(x^{5/3}(1+x^2))$ | — |
| $(x-3x^2)/(x^{4/3}(1+x))$ | — |

All five are continuous since v0.7096. The repair:
1. find a rational parameter $t$ of the curve ($t = b^{1/n}$, or
   $t = x/b^{1/n}$ when $b = cx^n + d$);
2. write each ArcTan argument as a rational function of $t$;
3. apply Rioboo's algorithm in $t$.

Placed side by side, the two show exactly where genus enters the real
presentation problem.

**Book placement.** The chapter on real and continuous presentation of the
logarithmic part (LogToArcTan, Rioboo, continuity), as its closing example:
first the solved genus-0 companion, then E1 as the open genus-1 case, with an
exercise asking for the piecewise correction.
