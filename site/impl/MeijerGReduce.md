---
references:
  - "A. P. Prudnikov, Yu. A. Brychkov and O. I. Marichev, *Integrals and Series*, vol. 3 (Gordon and Breach, 1990), sec. 8.4."
source:
  - src/special_functions/meijer_g.c
  - src/internal/RoachIntegrate.m
---
**Algorithm.** `builtin_meijer_g_reduce` checks for two arguments (otherwise `builtin_arg_error`) and a symbol second argument. On the first call it lazily loads `RoachIntegrate.m` (`mathilda_lazy_load_module`, once per symbol-table generation), then evaluates `Roach`MeijerGReduce[expr, x]` with messages suppressed and the `Check[]` fired-count restored. A `$Failed` or self-returning result leaves the call unevaluated. The package function replaces `UnitStep[1 - x]` by the inert indicator `Roach`Ind0[x]` and splits sums term by term. `Roach`mgTerm` splits each product: constants and powers of `x` stay outside, `E^(a + b x + ...)` is split into exponentials, and every other factor is converted on its own. An indicator is first merged into a factor that has a joint G form. `Roach`mgFactor` / `Roach`mgWhole` look the factor up in `Roach`GForm1`, the function -> G table of Prudnikov, Brychkov and Marichev used by `Integrate[..., Method -> "Roach"]`, and take a positive integer power of a convertible factor as that power of its G. `Roach`mgInactive` writes each G term as `C Inactive[MeijerG][...]`: three arguments for an argument `c x`; four arguments `w, 1/q` with `w = c^(1/q) x` when `q` is an integer and `w^q = c` checks exactly; otherwise three arguments at `c x^q`. `Roach`CQ` reads `{c, q}` off an argument of the form `c x^q`.

**Data structures.** Plain `Expr` rewriting in the `.m` package. Each table entry returns a list of `Roach`g[C, {an, ap}, {bm, bq}, c, q]` terms, which are rendered at the end; the indicator is a private inert head.

**Complexity / limits.** The cost is linear in the number of factors, plus the `Together`/`Simplify`/`PowerExpand` probes `Roach`CQ` runs on each argument. Coverage is exactly the `Roach`GForm1` table (exponential, trigonometric and hyperbolic functions, `Log[1 + c x^q]`, `ArcTan`/`ArcCot`, binomials, `Erf`/`Erfc`, exponential and trigonometric integrals, `Fresnel*`, incomplete `Gamma`, the four Bessel functions, `StruveH`, `EllipticK`/`EllipticE`). A factor outside it is kept as it is, and an expression with no convertible factor stays unevaluated. The rewrite is valid for `x > 0`.
