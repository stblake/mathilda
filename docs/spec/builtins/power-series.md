# Power Series

## SeriesData
Represents an explicit truncated power series.
- `SeriesData[x, x0, {a0, a1, ..., a_{k-1}}, nmin, nmax, den]`

The `ai` are the coefficients of the series about the expansion point `x0`.
The power of `(x - x0)` attached to `ai` is `(nmin + i)/den`, and a trailing
`O[x - x0]^(nmax/den)` term indicates the order at which higher terms have
been dropped. The coefficient list may be shorter than `nmax - nmin`: the
missing trailing coefficients are zero, so
`SeriesData[x, 0, {2, 1}, 0, 3, 1]^(-1)` is `1/2 - x/4 + x^2/8 + O[x]^3`.

**Features**:
- `Protected`.
- `SeriesData` is normally produced by `Series`. Its evaluator composes: when
  the variable has been replaced by another series `s` (in `t` about `t0`) --
  `Series[Sin[x], {x, 0, 5}] /. x -> Series[t + t^2, {t, 0, 5}]` -- the result is
  the composed series in `t`, `t + t^2 - t^3/6 - t^4/2 - 59/120 t^5 + O[t]^6`.
  `s` must tend to the expansion point: its constant term must equal `x0`
  (`SeriesData::scmp` otherwise) and it may not be a Laurent series
  (`SeriesData::scmn`); then the nested form stays. For `x0 = Infinity` the
  variable is `1/x`, so `s` must diverge. Puiseux outer series take the root
  with the `t`-power split off (`Sqrt` of `t^2 + t^3 + O[t]^6` is
  `t + t^2/2 + ...`), Laurent outer series move the O-term down by their
  leading exponent, symbolic coefficients are kept, and a coefficient that
  becomes a series in `t` combines with the rest. The O-term is exact: where
  the reference reports a shorter one for a Puiseux outer series composed
  with an inner series of valuation above 1 (`O[t]^4` for
  `Sqrt[x] (1 + x) + O[x]^(7/2)` at `x -> t^2 + t^3 + O[t]^6`), Mathilda keeps
  the term it knows (`25/16 t^4 + O[t]^5`).
- A one-argument numeric function of a `SeriesData` composes to the series'
  order: `Sin[Series[x, {x, 0, 3}]]` is `x - x^3/6 + O[x]^4`, and likewise
  `Cos`, `Log`, `Sinh`, `ArcTan`, ... (only `Power`/`Exp` composed before).
  Where `f` has a Taylor or Laurent series about the constant term `s0` of the
  argument, that series is composed with the argument
  (`Gamma[1 + x + O[x]^4]` is `1 - EulerGamma x + ...`, `Gamma[x + O[x]^3]` is
  `1/x - EulerGamma + O[x]`); branch points (`Log` at 0) keep the expander. A
  function of a divergent (Laurent) series stays unevaluated, except `Log`
  (`Sin[1/x + O[x]^4]`, `E^(1/x + O[x]^4)`), as in the reference.
- A numeric function of a parameter and a series, `f[a, S]` with `a` free of
  the series, composes the same way: `BesselJ[0, x + O[x]^5]` is
  `1 - x^2/4 + x^4/64 + O[x]^6`.
- A symbolic or inexact power of a series with a nonzero leading exponent keeps
  the leading monomial outside: `(x - x^3/6 + O[x]^6)^a` is
  `x^a (1 - a/6 x^2 + ... + O[x]^5)`. An exponent that depends on the series
  variable is computed as `E^(exp Log[base])` through the series arithmetic, so
  `(1 + x + O[x]^5)^(x + O[x]^5)` is known to `O[x]^6`; a constant base
  (`2^S`) composes the series of `b^z` with `S`.
- `Exp` of a series `u` with leading exponent `nmin` keeps every kernel term
  `u^k` with `k nmin < order`; one was missing when `nmin` did not divide the
  order, so `Exp[x^2 + O[x]^3]` and `SeriesData[x, 0, {1, 1, 0}, 0, 3, 1]^x`
  lost their `x^2`.
- Standard printing renders the series as an ordinary mathematical sum:
  `a0 + a1 (x - x0) + a2 (x - x0)^2 + ... + O[x - x0]^p`. Zero
  coefficients are suppressed, and `x0 == 0` is displayed as simply `x`
  without the subtraction.
- `InputForm[...]` switches to the literal `SeriesData[x, x0, {...},
  nmin, nmax, den]` form, which round-trips through the parser.
- **Canonical form** (the reference's): coefficients at or past the O-term are
  dropped, trailing zero coefficients are dropped, leading ones advance `nmin`,
  and a series with no coefficient has `nmin == nmax`
  (`SeriesData[x, 0, {0, 0, 1, 2}, 0, 5, 1]` is `SeriesData[x, 0, {1, 2}, 2, 5, 1]`,
  `SeriesData[x, 0, {0, 0}, 0, 5, 1]` is `SeriesData[x, 0, {}, 5, 5, 1]`). Only
  numeric zeros are dropped (`0`, `0.`, `0``45`); `den` is never reduced.
  `Series` and the series arithmetic return the same form, so
  `Series[Sin[x], {x, 0, 5}] === SeriesData[x, 0, {1, 0, -1/6, 0, 1/120}, 1, 6, 1]`
  and the O-term of a product or power reads the true leading exponent
  (`Series[Sin[x], {x, 0, 5}]^2` is known to `O[x]^7`).
- **A series at a number** (what `/. x -> 2` makes) has a value only where the
  truncation does not matter, as in the reference: at the expansion point the
  leading behaviour (0, `a0`, or `Infinity`), at distance 1 the sum of the
  coefficients (so `Integrate[Series[Cos[x], {x, 0, 5}], {x, 0, 1}]` is
  `101/120`); anywhere else `SeriesData::ssdn` and `Indeterminate`.
- `FullForm[...]` shows the raw tree structure.
- `N[SeriesData[...]]` numericalises the variable, the point and the
  coefficients and leaves `nmin`, `nmax` and `den` exact, as the reference
  does: `N[SeriesData[x, 1/2, {1, 1/3}, 1, 5, 2]]` is
  `SeriesData[x, 0.5, {1., 0.333333}, 1, 5, 2]`.  A series with `5.` as an
  order is not a series (`Normal` and series arithmetic reject it).
- `Series` of an inexact expression keeps those fields exact and also keeps an
  exact expansion point exact: `Series[Exp[0.5 x], {x, 0, 3}]` is
  `SeriesData[x, 0, {1., 0.5, 0.125, 0.0208333}, 0, 4, 1]` (it was
  `SeriesData[x, 0., {...}, 0., 4., 1.]`, whose `Normal` was a polynomial in
  `0. + x`).  An inexact point (`{x, 0.5, 2}`) stays inexact.
- `Series` of an inexact expression is in general computed by rationalising it,
  expanding exactly and numericalising back at the input's precision (the
  leading-term zero tests need exact coefficients). A plain Taylor expansion
  of real analytic operations is instead computed numerically on the same
  rationalised input (see *Inexact analytic input is expanded numerically*
  below). Products of series whose coefficients are all MPFR reals convolve in
  MPFR at the smallest input precision, the twin of the machine-real
  convolution, rather than with two evaluator calls per term.

```mathematica
In[1]:= SeriesData[x, 0, {1, 1, 1/2, 1/6, 1/24, 1/120}, 0, 6, 1]
Out[1]= 1 + x + 1/2 x^2 + 1/6 x^3 + 1/24 x^4 + 1/120 x^5 + O[x]^6

In[2]:= InputForm[%]
Out[2]= SeriesData[x, 0, {1, 1, 1/2, 1/6, 1/24, 1/120}, 0, 6, 1]

In[3]:= SeriesData[x, 0, Table[i^2, {i, 10}], 0, 10, 1]
Out[3]= 1 + 4 x + 9 x^2 + 16 x^3 + 25 x^4 + 36 x^5 + 49 x^6 + 64 x^7 + 81 x^8 + 100 x^9 + O[x]^10

In[4]:= SeriesData[x, 2, {a, b, c}, 0, 3, 1]
Out[4]= a + b (x - 2) + c (x - 2)^2 + O[x - 2]^3

In[5]:= SeriesData[x, 0, {1, 2, 3}, 1, 7, 2]
Out[5]= Sqrt[x] + 2 x + 3 x^(3/2) + O[x]^(7/2)
```

### Calculus on SeriesData

`D` and `Integrate` operate on a `SeriesData` term-by-term, returning a new
`SeriesData` (matching the reference).

- **Differentiation w.r.t. the series variable** applies the power rule to each
  term: the coefficient of `(x - x0)^((nmin+i)/den)` is multiplied by
  `(nmin+i)/den` and the exponent drops by one. Both `nmin` and `nmax` decrease
  by `den`; the differentiated constant term becomes a leading zero and is
  trimmed.
- **Integration w.r.t. the series variable** raises each term: the coefficient
  is multiplied by `den/(nmin+i+den)` and the exponent rises by one. Both `nmin`
  and `nmax` increase by `den`. The constant of integration is taken to be `0`.
  A definite integral over the series variable integrates the truncated
  polynomial (`Normal`), as the reference does:
  `Integrate[Series[Cos[x], {x, 0, 5}], {x, 0, a}]` is `a - a^3/6 + a^5/120`.
  A genuine `(x - x0)^-1` term (nonzero residue) integrates to a `Log`, which
  becomes the coefficient of `(x - x0)^0`, as in the reference:
  `Integrate[Series[1/x + x, {x, 0, 3}], x]` is `Log[x] + x^2/2 + O[x]^5`.
- **With respect to a different variable** (when the expansion point `x0` is
  free of that variable), `D`/`Integrate` thread into the coefficients and keep
  the powers of `(x - x0)` unchanged. A coefficient that becomes zero (e.g. the
  `a`-derivative of an `a`-independent term) is dropped at either end by the
  canonical form, as `Series` drops it, so `D[Series[f, {x, x0, n}], a]` equals
  `Series[D[f, a], {x, x0, n}]`.
- **Coefficients that depend on the series variable** (v0.7440). A coefficient
  that is a polynomial in one log atom `Log[g]`, `g` a power of `x - x0`, is
  differentiated by the product rule (`d Log[g] = k dx/(x - x0)` lands on the
  same grid step as the power) and integrated by repeated parts:
  `D[Series[x Log[x], {x, 0, 3}], x]` is `1 + Log[x] + O[x]^3`,
  `Integrate[Series[Log[x], {x, 0, 3}], x]` is `x (-1 + Log[x]) + O[x]^5`. Any
  other dependence on `x` leaves `D`/`Integrate` unevaluated.
- **Series at Infinity** (v0.7440) are differentiated and integrated by the
  chain rule on the `t = 1/x` grid: `D[Series[1/(1 + x), {x, Infinity, 3}], x]`
  is `-1/x^2 + 2/x^3 - 3/x^4 + O[1/x]^5`; a `t^1` term integrates to `Log[x]`.
- **A parameter of the expansion point**: `D[s, a]` for a series about `x0(a)`
  applies `d/da (x - x0)^e = -e x0'(a) (x - x0)^(e - 1)` together with the
  coefficient derivatives (`D[Series[Sin[x], {x, a, 2}], a]` is
  `O[x - a]^2`). `Integrate` with respect to such a parameter, and every other
  declined case, stays unevaluated -- never `Derivative[...][SeriesData]`.

```mathematica
In[1]:= Integrate[Series[Exp[x], {x, 0, 8}], x]
Out[1]= x + 1/2 x^2 + 1/6 x^3 + ... + 1/362880 x^9 + O[x]^10

In[2]:= D[Series[Exp[x], {x, 0, 8}], x]
Out[2]= 1 + x + 1/2 x^2 + ... + 1/5040 x^7 + O[x]^8

In[3]:= Integrate[Series[1/x^2 + 1, {x, 0, 3}], x]
Out[3]= -1/x + x + O[x]^5
```

### Arithmetic on SeriesData

`Plus`, `Times`, and `Power` combine `SeriesData` objects (and `Divide` /
`Subtract`, which reduce to `Times[a, Power[b,-1]]` and `Plus[a, Times[-1,b]]`).
All operands are converted to series about the common `(x, x0)` and folded with
the internal series algebra; the result is truncated to the **minimum** O-term
order of the operands.

- **Operands that are not series** are expanded about the same point and order:
  a scalar (free of `x`) folds into the constant (`a0`) coefficient; the bare
  variable, polynomials, and transcendental functions are series-expanded with
  the full engine. Mixed exact/approximate coefficients (integer, bigint,
  rational, machine real, MPFR) combine per-coefficient, so adding a real folds
  it into `a0` while leaving the other coefficients exact, as in the reference.
- **A series in another variable** that does not involve `x` is a constant of
  the `x`-series: it becomes a coefficient, the canonically first variable
  outermost, as in the reference (`Series[Sin[x], {x, 0, 5}] + Series[Sin[y],
  {y, 0, 3}]` is a series in `x` whose constant coefficient is the `y`-series).
  `Normal` keeps that nesting (`x (1 - y^2/2) + x^3 (-1/6 + y^2/12)`), and
  `Series[s, {y, ...}]` of a series in `x` whose coefficients depend on `y`
  expands each coefficient.
- **Incompatible operands** — a series about the same variable at a different
  point, or one whose variable occurs in the other — leave the
  `Plus`/`Times`/`Power` **unevaluated** (a symbolic sum or product of the
  `SeriesData` objects).
- **Power**: integer exponents (including negative, via series inversion) and
  exponents free of the series variable are handled directly. An exponent that
  depends on the series variable, or an ordinary base raised to a series
  exponent (e.g. `2^Series[...]`), is computed as `Exp[exp*Log[base]]`.
- **A function of a series** `f[P + O[t]^N]` (v0.7441) is the expansion of
  `f[P + l t^N]` for a fresh symbol `l`, and its O-term sits where `l` first
  appears -- exactly the order the argument determines: `Zeta[x + O[x]^6]` has
  `O[x]^6` (it claimed `O[x]^8`), `Log[x + x^2 + O[x]^4]` has `O[x]^3`. The
  non-holomorphic heads (`Re`, `Im`, `Conjugate`, `Abs`, `Arg`, `Sign`) and the
  piecewise-constant ones stay unevaluated, and so does a pole applied to a
  series with no known term (`Gamma[O[x]^3]`).
- An operand involving `1/x` in a sum or product of series at Infinity is
  expanded in `1/x`; an operand whose expansion needs a constant or phase kept
  outside the series (a branch point) declines rather than dropping it; a
  high-order pole is re-padded so a sum such as `(1 + O[x]^3) + 1/Sin[x]^20`
  keeps its constant term.

```mathematica
In[1]:= Series[Exp[x], {x, 0, 2}] + 1
Out[1]= 2 + x + x^2/2 + O[x]^3

In[2]:= x Series[Sin[x], {x, 0, 5}]
Out[2]= x^2 - x^4/6 + x^6/120 + O[x]^7

In[3]:= Series[Exp[x], {x, 0, 2}] Series[Exp[x], {x, 0, 3}]
Out[3]= 1 + 2 x + 2 x^2 + O[x]^3

In[4]:= Series[Exp[x], {x, 0, 2}]^3
Out[4]= 1 + 3 x + 9 x^2/2 + O[x]^3

In[5]:= 2^Series[x, {x, 0, 3}]
Out[5]= 1 + Log[2] x + Log[2]^2/2 x^2 + Log[2]^3/6 x^3 + O[x]^4
```

## O
- `O[x]^n` represents a term of order `x^n`; `O[x, x0]^n` one of order
  `(x - x0)^n`. `O[x]` is `SeriesData[x, 0, {}, 1, 1, 1]`, so it combines with
  the series arithmetic: `x + O[x]^3`, `Sin[x] + O[x]^4` (`x - x^3/6 + O[x]^4`),
  `O[x]^3 + O[x]^5` (`O[x]^3`), `O[x]^3 x` (`O[x]^4`), `O[x] + O[y]`. A series
  with no coefficient raised to a rational power `p/q` is `O[x]^(n p/q)`;
  a negative power also reports `Series::sbyc`, as in the reference. At an
  infinite point the series variable is `1/x` (`O[x, Infinity]` is `O[1/x]`).
  The O-term of order 1 prints as `O[x]`. `Protected`.

## Series

`Assumptions :> a` is `Assumptions -> a` (evaluated), and `Assumptions -> Automatic`, the registered default, is the plain call: the `:>` form was taken for one more expansion spec and threaded into every coefficient (`SeriesData[x, 0, {Series[1, Assumptions :> Automatic], ...}]`).

**Audit wave 4.** An equation or inequality threads: `Series[x == Sin[x], {x, 0, 3}]` is `(x + O[x]^4) == (x - x^3/6 + O[x]^4)`. `Normal` drops the O-terms of the coefficients of a multivariate series too, and `SeriesCoefficient[f, {x, x0, m}, {y, y0, n}]` is the iterated coefficient.

Produces the power-series expansion of an expression about a point.
- `Series[f, {x, x0, n}]` — Taylor/Laurent/Puiseux expansion up to order `(x - x0)^n`.
- `Series[f, x -> x0]` — leading-term form. The engine scans the internal expansion for the first non-zero coefficient at exponent `e1` and the next non-zero at `e2 > e1`; the reported `O`-term lands at exponent `e2` (or `e1 + 1` when no further non-zero term exists). So `Series[Sin[x] - x, x -> 0]` returns `-x^3/6 + O[x]^5`, `Series[f[x], x -> 0]` returns `f[0] + O[x]^1`, and analytic-at-x0 inputs collapse to their constant plus `O[x - x0]^1`.
- `Series[f, {x, x0, nx}, {y, y0, ny}, ...]` — iterated multivariate expansion. Each inner coefficient is itself a `SeriesData` in the next variable.
- `ArcTan`/`ArcCot` of an argument that blows up at the expansion point take the constant `Sign[k] Pi/2`, where `k` is the argument's leading coefficient. The sign comes from the N value of a numeric `k` (so `1/(1 - Sqrt[3])` gives `-Pi/2`), from the assumptions for a symbolic `k`, and otherwise from the reference's `Sqrt[k^2]/k` factor (v0.458). `Limit` inherits this, so `Limit[2 ArcTan[x/(1 - Sqrt[3])], x -> Infinity]` is `-Pi`.
- `Series[f, {x, Infinity, n}]` — expansion at infinity, substituting `x -> 1/u` internally. The emitted `SeriesData` uses `Power[x, -1]` as its variable, so the series prints in powers of `1/x` with an `O[1/x]^(n+1)` term. An integer power `(1/x)^k` is displayed as the equivalent power of `x`, as the reference does: `Series[x + 1/x, {x, Infinity, 2}]` prints `x + 1/x + O[1/x]^3` and `Series[x^2 + x, {x, Infinity, 1}]` prints `x^2 + x + O[1/x]^2` (these previously printed `1/1/x + ...` and `1/(1/x)^2 + 1/1/x + ...`, the first of which re-reads as `1/x`). A fractional power stays `(1/x)^(p/q)` (`Series[Sqrt[x + 1], {x, Infinity, 1}]` = `1/Sqrt[1/x] + 1/2 Sqrt[1/x] + O[1/x]^(3/2)`), because `(1/x)^(1/2)` is not `x^(-1/2)` on the negative reals a `-Infinity` expansion lives on. When the series is a summand of a larger sum (`Series[PolyGamma[0, x], {x, Infinity, 4}]` is `Log[x] + SeriesData[...]`) its terms are printed inline, so the signs read `Log[x] - 1/(2 x) - ...`, not `Log[x] + -1/(2 x) ...`. Every printed form re-parses, `O`-terms dropped, to the series' `Normal`.

**Features**:
- The expansion is dense (one coefficient slot per exponent), so an order no machine can hold -- `Series[x, {x, 0, 2^62}]` -- emits `General::nomem` and throws the memory `SystemException` rather than sizing the buffer unchecked; a constant is still returned verbatim at any order (audit Series#1, v0.6708).
- `Protected` only — **`Series` does not hold its arguments**, matching the reference (and `Limit`, `D` and `NSeries` here). So a *named* argument behaves exactly like the literal it stands for: `s = {x, 0, 3}; Series[Exp[x], s]` expands, `Series[Exp[x], Sequence @@ {{x, 0, 3}}]` splices, `l = {Sin[x], Cos[x]}; Series[l, {x, 0, 2}]` threads into a list of two series just as the literal list does, and a call that cannot be expanded echoes the evaluated argument rather than the name. (Through v0.235 these all froze: `Series` carried a stray `HoldAll`.)
- **A variable naming a symbol is resolved**, because that is what ordinary argument evaluation does: `Module[{w}, w = Unique["w"]; Normal[Series[Sqrt[1 + w^4], {w, 0, 4}]]]` expands in the generated symbol and gives `1 + w11^4/2`. This matters for any `.m` routine that expands in a freshly generated symbol — without the resolution the symbol does not occur in the expression at all, the expression is *constant* in it, and the "series" is the input itself, returned silently with no message. `SeriesCoefficient` resolves the same way.
- **Compound expansion variables** (v0.6130). As in the reference, the variable may be any expression that is not a numeric quantity and not built by `Plus`, `Times` or `Power`: `g[q]`, `a[1]`, `Log[y]`, `Derivative[1][f][x]`. Like `D`, the variable is treated as an independent symbol: it is replaced by a fresh symbol in the body and the spec, the expansion runs on that, and the variable is put back, so `Series[f[g[q]], {g[q], 0, 2}]` is `SeriesData[g[q], 0, {f[0], f'[0], f''[0]/2}, 0, 3, 1]`. `x^2`, `x + y` and `Sin[2]` still give `Series::ivar`. `SeriesCoefficient` accepts the same variables.
- **Otherwise the expansion variable must be a symbol.** Anything else — a variable carrying a numeric value, or a literal non-symbol of the excluded shapes — declines with `Series::ivar` / `SeriesCoefficient::ivar` (`5 is not a valid variable.`) and leaves the call unevaluated, as in the reference and as `NSeries` already did. Nothing downstream type-checks the variable, so this is a correctness gate rather than tidiness: with `x = 5` in scope the spec is `{5, 0, 3}`, the "free of x" early-out cannot fire for a literal that occurs in the body, and the Taylor engine would otherwise answer `Series[Sin[5], {5, 0, 3}]` = `5 - 1/6 5^3 + O[5]^4`. A second argument that is no spec at all (`Series[f, x]`), and an unrecognised option name, are left unevaluated *silently*, as before. The message is capped at three consecutive appearances per head and re-armed by the next well-formed call, because the iterator heads are `HoldAll` and bind a fresh value per step — `Plot[Normal[Series[Sin[x], {x, 0, 5}]], {x, 0, 1}]` would otherwise print one line per sample point. That spelling needs `Plot[Evaluate[...], ...]`, exactly as in the reference.
- Products and integer powers of series whose coefficients are all machine
  reals (or exact zeros) are convolved in doubles, in the same order as the
  general coefficient loop (so with the same values), instead of evaluating a
  `Times` and a `Plus` per coefficient pair: `s^30` of a 30-term machine series
  1 ms -> 0.04 ms. A non-normal intermediate (overflow, underflow) takes the
  general path.
- An elementary kernel (`Sin`, `Exp`, `Log`, ...) of a rational monomial
  argument `c (x - x0)^e` is the kernel's own coefficient list rescaled,
  `K_k c^k` at `(x - x0)^(k e)`. It is built that way rather than through
  FLINT's `compose_series` and the two coefficient conversions around it. The
  coefficients are the same exact rationals: an exact
  `Series[(2 Sin[z])^20, {z, 0, 30}]` went from 0.51 ms to 0.33 ms.
- **Inexact analytic input is expanded numerically.** `Series` of an
  expression carrying machine or MPFR numbers rationalizes it as before (so
  `0.1` still means `1/10`). When the expansion is a plain Taylor series of
  `Plus`, `Times`, `Power`, `Exp`, `Log`, `Sin`, `Cos`, `Sinh` and `Cosh`, it is
  then computed in MPFR at the answer's precision plus guard bits, rather than
  exactly and numericalized afterwards. Each coefficient carries a bound on the
  size of the terms summed into it. A coefficient below that bound's rounding
  level is the exact expansion's zero (`Cos[x]^2 + Sin[x]^2 - 1.` gives
  `0.` coefficients, not rounding noise). If a coefficient cannot be resolved
  to the answer's precision, or the expansion has a pole, a branch point, a
  symbolic parameter or a complex constant, the call takes the exact round
  trip. The result has the same form as before: full coefficient list, `nmin`
  0, numericalized zeros, input precision kept. At arbitrary precision the
  series is numericalized as a whole, exact zeros included, as the round trip
  does. Its zeros then carry the guard accuracy (`0``49.` for 30-digit input),
  not that of a bare `N[0, 30]`. Accuracy-30 zeros cost a 110 × 110
  Schroeder solve 10 of its 60 digits through significance arithmetic. The values are now correctly
  rounded. The old route evaluated the symbolic coefficient in doubles, so
  `Series[(2.^(z/2 + 1) - 2)^3, {z, 0, 5}]` gave
  `0.33302465198892944` at `z^3` where `Log[2]^3 = 0.333024651988929479...`.
  The exact route spelled `2^(z/2 + 1)` with `Log[2]^k` symbolically, which is
  where the time went. `Series[(2.^(z/2 + 1) - 2)^30, {z, 0, 30}]` went from
  30 ms to 0.1 ms. The same at 60 digits and order 110 went from ~0.6 s to
  under 1 ms per power. Powers use Miller's recurrence, which is O(n^2) for any
  exponent. A small integer power whose high-order coefficients cancel in that
  recurrence is recomputed by convolution.
- Threaded over lists: `Series[{f1, f2, ...}, spec]` becomes `{Series[f1, spec], Series[f2, spec], ...}`.
- **A function of a Puiseux argument.** `f[..., g(x), ...]` with `g` the only
  argument that depends on `x`, `g = g0 + u` a Taylor or Puiseux series
  (`u -> 0`), and `f` analytic in that slot at `g0` expands as
  `Sum_k f^(k)(g0)/k! u^k`, the derivatives taken in the slot. The
  Taylor-via-`D` fallback cannot do this, because the composite's
  `x`-derivatives are already infinite at `x0`. So every head without its own
  kernel was left unexpanded: `Series[Erf[Sqrt[x]], {x, 0, 2}]` is now
  `(2 Sqrt[x])/Sqrt[Pi] - (2 x^(3/2))/(3 Sqrt[Pi]) + O[x]^(5/2)`,
  `EllipticF[Sqrt[x], m]` is `Sqrt[x] + 1/6 m x^(3/2) + O[x]^(5/2)`, and
  `Gamma[1 + Sqrt[x]]`, `EllipticPi[n, Sqrt[x], m]`,
  `ExpIntegralEi[1 + Sqrt[x]]` and `EllipticF[ArcSin[Sqrt[2/(z - 1)]], m]` at
  `z = Infinity` all expand. Analyticity is read off the derivatives: every
  `f^(k)(g0)` must be finite. A `Derivative` of a non-analytic head (`Abs`,
  `Sign`, `Re`, `Clip`), a `Piecewise` (`Floor`, `Round`, `UnitStep`) or a
  `DiracDelta` (`HeavisideTheta`) declines, and so does a pole or branch point
  at `g0`. A `Derivative` of any other symbol is a formal Taylor coefficient,
  as Taylor-via-`D` gives for `g[x]` (issue #285): an undefined `g` is
  expanded formally, so `Series[g[Sqrt[y]], {y, 0, 1}]` is
  `SeriesData[y, 0, {g[0], g'[0], g''[0]/2}, 0, 3, 2]`, and
  `g[y^(1/3)]`, `g[a + Sqrt[y]]`, `g[b, Sqrt[y]]` (a `Derivative[0, k]`
  coefficient), `g'[Sqrt[y]]` and `Zeta[2 + Sqrt[x]]` (`Zeta'[2]`) expand
  the same way.
- Handles Taylor expansions for smooth functions, Laurent expansions where the function has a pole at `x0`, Puiseux expansions for fractional-power cases such as `Sqrt[Sin[x]]`, and logarithmic expansions for cases like `x^x` where `Log[x]` survives as a symbolic coefficient.
- `Gamma`, `PolyGamma` and `Beta` expand at their **poles** (an argument whose
  value at `x0` is a non-positive integer `−n`). The argument is shifted off the
  pole by the functional equations `Gamma[u] = Gamma[u+n+1]/(u (u+1) ... (u+n))`
  and `PolyGamma[m,u] = PolyGamma[m,u+n+1] − (−1)^m m! Σ_{k=0}^{n} (u+k)^−(m+1)`,
  and `Beta` is written as its Gamma ratio. So `Series[Gamma[s], {s,0,1}]` is
  `1/s − EulerGamma + (EulerGamma² + Pi²/6) s/2 + O[s]^2` and
  `Series[PolyGamma[s], {s,0,1}]` is `−1/s − EulerGamma + Pi² s/6 + O[s]^2`.
  Before, these were left unevaluated, and so `Limit` could not resolve
  `Limit[Gamma[s] Sin[s], s → 0]`.
- `PolyLog[s, u]` (order `s` free of the variable) expands where `u` vanishes by its defining series `Sum u^k/k^s`, composed through `u`'s own series: `Series[PolyLog[2, t], {t, 0, 3}]` = `t + t^2/4 + t^3/9 + O[t]^4`, `Series[PolyLog[3, 2 t^2], {t, 0, 4}]` = `2 t^2 + t^4/2 + O[t]^5`. Taylor via `D` cannot reach it (`Li_(s-1)(u) u'/u` is 0/0 at `u = 0`), so this also decides limits such as `Limit[Log[t] PolyLog[2, t], t -> 0]` = `0`, the endpoint values of the polylogarithm ladder.
- Symbolic parameters in exponents are supported: `Series[(1 + x)^n, {x, 0, 4}]` returns the binomial expansion with `n` kept unexpanded.
- Approximate numeric coefficients flow through series arithmetic unchanged.
- For unknown heads (e.g. `f[x]` where `f` has no rules), the engine falls back to naive Taylor via `D` at the expansion point; the coefficients appear as `Derivative[k][f][x0]`.
- **Assumptions** — `Series` honours assumptions through the same three channels as `Limit` and `PossibleZeroQ`: the `Assumptions -> assm` **option** (matched by its LHS symbol `Assumptions`, so it is not confused with a leading-term spec `x -> x0`), an ambient **`Assuming[assm, ...]`** scope, and a direct **`$Assumptions`** assignment (e.g. via `Block[{$Assumptions = assm}, ...]`). The option overrides the ambient value; a `True`/`Automatic`/inconsistent/uninformative assumption reproduces the assumption-free result byte-for-byte. Assumptions reach the expansion in three places:
  - *Sign of the expansion variable* — selects the branch of the logarithmic expansions at `x = 0` (`ExpIntegralEi`, `LogIntegral`, `CosIntegral`, `CoshIntegral`). Under `x < 0` (proved by the assumption context) `Log[x]` is emitted as `Log[-x]`; otherwise the principal `x > 0` form is used.
  - *Non-analytic heads, resolved by the sign at the expansion point* — `Abs[g]`, `Sign[g]`, `UnitStep[g]`, `Sqrt[g^2]`, `Conjugate[g]` have no Taylor series, but collapse to an analytic form once the assumptions pin the argument's sign or reality: `Series[Abs[x], {x, 0, 3}, Assumptions -> x > 0]` = `x + O[x]^4` (and `-x + O[x]^4` for `x < 0`); `Sign[x] -> ±1`, `UnitStep[x] -> 1`/`0`, `Conjugate[x] -> x` for real `x`. When the argument is not the bare variable, the branch is fixed by the sign of `g` **at the expansion point** `g(x0)`, since `Abs`/`Sign`/`UnitStep` are locally smooth/constant wherever the argument is nonzero: `Series[Abs[x - a], {x, 0, 2}, Assumptions -> a > 0]` = `a - x` (because `(x-a)|_{x=0} = -a < 0`), and `x - a` for `a < 0`. The sign query at the point goes through the Reduce/CAD bridge, so a compound value like `-a` or `b - c` (under `b > c`) is decided, not just a bare signed symbol. Without an assumption these fall back to the naive `Derivative[Abs][0]` Taylor row, as before.
  - *Even-order roots under `x < 0`* — when the radicand vanishes to an even order `2m` at the origin, the series machinery factors the leading monomial and takes the principal `+` root, giving `x^m`; for real `x < 0` the true value is `|x|^m`, so an **odd** extracted exponent flips the whole series sign. Under `x < 0`: `Series[Sqrt[1 - Cos[x]], {x, 0, 2}]` = `-x/Sqrt[2]` (vs `x/Sqrt[2]` for `x > 0`), and `Series[Sqrt[x^4 + a x^2], {x, 0, 3}, Assumptions -> a > 0 && x < 0]` = `-Sqrt[a] x - x^3/(2 Sqrt[a])`. This is the "hidden square" generalization of the explicit `Sqrt[x^2] -> ±x` handler (the radicand need not be literally `g^2`).
  - *Coefficient cleanup* — the final coefficients are simplified under the assumptions via the shared `apply_assumption_rules` rewriter (no `Simplify` search): `Sqrt[a^2] -> a`, `Abs[a] -> a` (for `a > 0`; `-a`/`Abs[a]` for `a < 0`/real), `(a^2)^r -> a^(2r)`, `Log[a^p] -> p Log[a]`, `Sign[a] -> ±1`, the principal imaginary branch of a half-integer power of a negative real `a^(p/2) -> I^p (-a)^(p/2)` (so `Sqrt[a] -> I Sqrt[-a]`, `1/Sqrt[a] -> -I/Sqrt[-a]` for `a < 0`), and integer/parity facts such as `Cos[n Pi] -> (-1)^n`. So `Series[Sqrt[a^2 + x], {x, 0, 2}, Assumptions -> a > 0]` = `a + x/(2a) - x^2/(8 a^3) + O[x]^3`, whereas the no-assumption form keeps `Sqrt[a^2]`; and `Series[Sqrt[a - x], {x, 0, 1}, Assumptions -> a < 0]` = `I Sqrt[-a] + (I/2) x/Sqrt[-a]` (vs the real branch `Sqrt[a] - x/(2 Sqrt[a])` for `a > 0`). Only subterms keyed on a proven symbol are touched (a coefficient free of such symbols — the entire no-assumption case — is returned unchanged), and `Element[a, Complexes]` correctly leaves `Sqrt[a^2]` alone.

  The assumption is forwarded into each inner variable for multivariate expansions.

**Coefficient arithmetic** automatically promotes to BigInt-backed `Rational` when 64-bit numerators or denominators would overflow, so previously-overflowing Laurent/Puiseux cases like `Series[1/Sin[x]^10, {x, 0, 2}]` and `Series[Sqrt[Log[1 + x]], {x, 0, 12}]` now produce exact coefficients (at the cost of slower evaluation for large orders).

Inverse trigonometric and inverse hyperbolic heads (`ArcSin`, `ArcCos`, `ArcTan`, `ArcCot`, `ArcSinh`, `ArcCosh`, `ArcTanh`, `ArcCoth`) are handled by direct series kernels at `u = 0` rather than by naive repeated differentiation, which would blow up expression size exponentially for higher orders. `ArcCosh` uses the principal-branch identity `ArcCosh[u] = I*ArcCos[u]`, so its expansion at `x = 0` has the expected `I*Pi/2` constant term and imaginary coefficients.

Forward reciprocal heads (`Sec`, `Csc`, `Cot`, `Sech`, `Csch`, `Coth`) are rewritten as `1/Cos[x]`, `1/Sin[x]`, `Cos[x]/Sin[x]`, etc., before expansion. Inverse reciprocal heads (`ArcSec`, `ArcCsc`, `ArcSech`, `ArcCsch`) are rewritten via the identities `ArcSec[z] = ArcCos[1/z]`, `ArcCsc[z] = ArcSin[1/z]`, `ArcSech[z] = ArcCosh[1/z]`, `ArcCsch[z] = ArcSinh[1/z]`, so that a blowing-up inner series (e.g. `z = 1/x`) collapses to a convergent kernel case rather than triggering spurious `Power::infy` warnings.

Expansions where the inner series diverges at the expansion point (e.g. `Series[f[1/x], {x, 0, n}]`) are handled via dedicated at-infinity identities:
- `ArcCoth[1/u] = ArcTanh[u]`, `ArcCot[1/u] = ArcTan[u]` (handled at the series level via inner-series inversion).
- `ArcTan[u] = Pi/2 - ArcTan[1/u]` when the argument blows up (the `+Infinity` real direction). Unlike `ArcCot`/`ArcCsc`/`ArcSec`/`ArcCoth` — whose reciprocal-argument value at the singular point is finite, so the generic `x -> 1/u` Taylor path already handles them — `ArcTan[1/u]` probes `ArcTan[ComplexInfinity]` (Indeterminate) at `u = 0`, so `ArcTan` needs this explicit kernel identity to compose inside `Plus`/`Times` (e.g. `Series[x (Pi/2 - ArcTan[x]), {x, Infinity, n}]`). The bare `Series[ArcTan[x], {x, Infinity, n}]` = `Pi/2 - 1/x + 1/(3 x^3) - 1/(5 x^5) + O[1/x]^(n+1)` is also emitted directly.
- `ArcTanh[1/u] = I*Pi/2 + ArcTanh[u]` (principal branch).
- `ArcSinh[1/v] = -Log[v] + Log[1 + Sqrt[1 + v^2]]` and `ArcCosh[1/v] = -Log[v] + Log[1 + Sqrt[1 - v^2]]` (handled by rewriting at the expression level; the symbolic `-Log[x]` term rides the existing `Log[x]` symbolic-coefficient path).

**Asymptotic expansions at Infinity for special functions with essential singularities**: Some functions have no Laurent series at `Infinity` because their leading behaviour is an essential singularity (a factor like `E^x`). For these the generic `x -> 1/u` substitution would hand a pole to naive Taylor, so they are emitted from dedicated asymptotic identities with the essential factor kept symbolic:
- `Series[ExpIntegralEi[x], {x, Infinity, n}]` returns `E^x (1/x + 1/x^2 + 2/x^3 + ... + O[1/x]^(n+1))`, i.e. `Times[Power[E, x], SeriesData[Power[x, -1], 0, {0!, 1!, ..., (n-1)!}, 1, n+1, 1]]` (DLMF 6.12.2: `Ei(x) ~ E^x Σ_{k≥0} k!/x^(k+1)`). The `E^x` factor rides the expression-level `Times` exactly as a symbolic `x^alpha` prefactor does.
- `Series[Erf[x], {x, Infinity, n}]`, `Series[Erfc[x], ...]`, `Series[Erfi[x], ...]` return the error-function asymptotic expansions (DLMF 7.12.1), each an `Exp[±x^2]` essential-singularity prefactor times a Laurent series in `1/x` with only odd powers populated. `Series[Erf[x], {x, Infinity, 2}]` → `1 + E^(-x^2) (-1/(Sqrt[Pi] x) + O[1/x]^3)` (the leading `1` is the limit); `Erfc = 1 - Erf` uses the negated multiplier without the constant; `Erfi` has all-positive coefficients and a growing `Exp[+x^2]` prefactor. The general coefficient is `a_k = (2k-1)!!/(2^k Sqrt[Pi])` at `x^-(2k+1)`, with alternating signs for `Erf`/`Erfc`.
- `Series[LogGamma[x], {x, Infinity, n}]` returns the Stirling expansion (DLMF 5.11.1): an *additive* growth head `(x - 1/2) Log[x] - x + Log[2 Pi]/2` (kept symbolic, as the `E^x` prefactor is for `ExpIntegralEi`) plus a Bernoulli Laurent tail `Σ_{k≥1} B_{2k}/(2k(2k-1)) x^-(2k-1)` in `1/x`, i.e. `1/(12x) - 1/(360 x^3) + 1/(1260 x^5) - ...`. `Series[LogGamma[x], {x, Infinity, 2}]` → `1/2 Log[2 Pi] - x + Log[x] (-1/2 + x) + 1/(12 x) + O[1/x]^3`. (`Gamma[x] = Exp[LogGamma[x]]` still has no series at infinity — it diverges — so `Series[Gamma[x], {x, Infinity, n}]` stays unevaluated.)
- `Series[PolyGamma[m, x], {x, Infinity, n}]` returns the polygamma Stirling expansion (DLMF 5.11.2). The digamma `m = 0` mirrors `LogGamma`: an additive `Log[x]` growth head plus a Laurent tail `-1/(2x) - Σ_{k≥1} B_{2k}/(2k) x^-(2k)`, so `Series[PolyGamma[0, x], {x, Infinity, 4}]` → `Log[x] - 1/(2x) - 1/(12 x^2) + 1/(120 x^4) + O[1/x]^5`. For `m ≥ 1` it is a pure Laurent series in `1/x` with leading power `x^-m` (decays to 0): `PolyGamma[m, x] ~ (-1)^(m-1) [ (m-1)!/x^m + m!/(2 x^(m+1)) + Σ_{k≥1} B_{2k}(2k+m-1)!/(2k)! x^-(2k+m) ]`. E.g. `Series[PolyGamma[1, x], {x, Infinity, 5}]` → `1/x + 1/(2 x^2) + 1/(6 x^3) - 1/(30 x^5) + O[1/x]^6`. `PolyGamma[x]` (unindexed) normalises to `PolyGamma[0, x]`. A requested order below the leading power `m` yields a pure `O[1/x]^(n+1)`.
- **Expansion at `-Infinity`** is handled by reflection: `Series[f, {x, -Infinity, n}]` is computed as `Series[f[x -> -x], {x, +Infinity, n}]` and then reflected back `x -> -x`, so the entire `+Infinity` machinery (the special-function asymptotics above and the generic `x -> 1/u` path) is reused verbatim. The result is reported in the canonical `1/x` variable: `Series[Sqrt[x^2 + a x], {x, -Infinity, 1}, Assumptions -> Element[a, Reals]]` = `-x - a/2 + a^2/(8 x) + O[1/x]^2` (the `+Infinity` twin with the odd-exponent terms sign-flipped), and `Series[Sqrt[a^2 x^2 + b x], {x, -Infinity, 1}, Assumptions -> a > 0 && Element[b, Reals]]` = `-a x - b/(2 a) + b^2/(8 a^3 x) + O[1/x]^2`. Because `-Infinity` never reaches the finite-`x0` arithmetic, this path emits none of the spurious `Infinity::indet` warnings the pre-reflection code did.
- **Parametric (scaled) arguments at infinity.** For a head applied to a homogeneous linear argument `c*x` (with `c` free of `x` and its sign known under the assumptions), the sign of `c` selects the branch/direction:
  - *`ArcTan[c x]`* emits `Sign[c] Pi/2 - 1/(c x) + ...`: `Series[ArcTan[a x], {x, Infinity, 1}, Assumptions -> a > 0]` = `Pi/2 - 1/(a x)`, and `-Pi/2 - 1/(a x)` for `a < 0` (the argument runs to `-Infinity`). Composes with the `-Infinity` reflection, so `{x, -Infinity, 1}` flips accordingly.
  - *Saturating heads* `Erf`/`Erfc`/`Tanh`/`FresnelS`/`FresnelC` limit to a sign-dependent constant: `Erf[c x] -> Sign[c]`, `Tanh[c x] -> Sign[c]`, `Erfc[c x] -> 0`/`2`, `FresnelS[c x]`/`FresnelC[c x] -> ±1/2` (at order 0). Emitted directly for the scaled form (the bare `H[x]` emitter, which keeps the exponential/oscillatory tail, is unchanged).
  - *`ArcCosh[c x]`/`ArcSinh[c x]`* take the correct principal branch for `c < 0` via the reflections `ArcCosh[c x] = I Pi + ArcCosh[-c x]` and `ArcSinh[c x] = -ArcSinh[-c x]`: `Series[ArcCosh[a x], {x, Infinity, 1}, Assumptions -> a < 0]` = `I Pi + Log[-2 a x] + ...` (previously the wrong `-I Pi` branch).
  - *Growth/decay heads* `ExpIntegralEi[c x]` and `ExpIntegralE[1, c x]` (`c > 0`) carry the scaled asymptotic: `Series[ExpIntegralEi[a x], {x, Infinity, 1}, Assumptions -> a > 0]` = `E^(a x)/(a x) + O[...]`, and `ExpIntegralE[1, a x]` = `E^(-a x)/(a x) + O[...]`.
- `Series[ExpIntegralE[1, x], {x, Infinity, n}]` returns the first-kind exponential-integral asymptotic (DLMF 6.12.1): `E_1(x) ~ E^(-x) Σ_{k≥0} (-1)^k k!/x^(k+1)` = `E^(-x)(1/x - 1/x^2 + 2/x^3 - ...)`, the decaying `E^(-x)` kept as a symbolic prefactor (mirroring `ExpIntegralEi`).
- `Series[Zeta[x], {x, Infinity, n}]` returns the truncated Dirichlet head `1 + 2^-x + 3^-x + ... + (n+1)^-x`. Because `Zeta[x] = Σ_{k≥1} k^-x` and each `k^-x = Exp[-x Log[k]]` is exponentially smaller than the previous as `x → +∞`, the natural asymptotic scale here is *exponential* (`2^-x`), not a power of `1/x` — so this is a plain `Plus` of powers, not a `SeriesData` with an `O`-term. `n` counts the correction terms kept (bases `2..n+1`); the leading `1` is always present. This is exactly the exp-log form the Gruntz mrv engine consumes to resolve limits like `(Zeta[x] - 1) 2^x → 1` and `Log[Zeta[x] - 1]/x → -Log[2]`.

**Branch phase of a fractional power or Log of a vanishing base** (v0.6162). Near a zero of the base, `s = a0 t^r (1 + u)` with `t = x - x0` and `r = nmin/den`, and `s^alpha = P(t) t^(r alpha) (1 + u)^alpha`, where the phase `P(t) = (a0 t^r)^alpha / t^(r alpha)` is constant on each real half-line but is **not** `a0^alpha` in general. It is kept in the coefficient, as the reference system does: `Series[Sqrt[x^2], {x, 0, 2}]` = `SeriesData[x, 0, {Sqrt[x^2]/x, 0}, 1, 3, 1]`, `Series[Sqrt[x^2 + x^3], {x, 0, 2}]` = `(Sqrt[x^2]/x) x + (Sqrt[x^2]/(2 x)) x^2 + O[x]^3`, `Series[Sqrt[-x], {x, 0, 1}]` = `(Sqrt[-x]/Sqrt[x]) Sqrt[x] + ...`. Likewise the constant `Log[a0 t^r]` of `Log[s]` is no longer split as `Log[a0] + r Log[t]`: `Series[Log[x^2], {x, 0, 2}]` = `Log[x^2] + O[x]^3`, `Series[Log[-x], ...]` = `Log[-x] + ...` (they were `2 Log[x]` and `I Pi + Log[x]`, both wrong for `x < 0`). The splits that are exact still happen: a positive factor of `a0` comes out (`Sqrt[2 x + x^2]` = `Sqrt[2] Sqrt[x] + ...`, `Log[2 x]` = `Log[2] + Log[x] + ...`), and for `-1 < r <= 1` with no residual sign the phase is `1` (`Sqrt[x]`, `Sqrt[Sin[x]]`, `Log[Sqrt[x]] = Log[x]/2`). When the side of `x0` is known the phase is its value at `t = +-1`: at `+Infinity` (`t = 1/x > 0`) and under `Assumptions -> x > x0` it is `a0^alpha` / `Log[a0] + r Log[t]`, the old coefficient; under `x < x0`, e.g. `Series[Sqrt[x^2 + x^3], {x, 0, 2}, Assumptions -> x < 0]` = `-x - x^2/2 + O[x]^3`, `Series[Log[x^2] - 2 Log[x], {x, 0, 2}, Assumptions -> x < 0]` = `-2 I Pi + O[x]^3`.

**Half-Pi constants of ArcTan / ArcCot / ArcTanh / ArcCoth at a pole or zero of the argument** (v0.6162). `ArcTan[1/v]` = `ArcCot[v]` = `(Pi/2) v Sqrt[v^-2] - ArcTan[v]`, and `ArcTanh[1/v]` = `ArcCoth[v]` = `-(Pi/2) v Sqrt[-v^-2] + ArcTanh[v]`, for vanishing `v ~ lead (x - x0)^r`. The constant is `(Pi/2) Sign[v]` / `-(I Pi/2) Sign[v]` on the real line. It is resolved to a number when the sign of the whole monomial is known: from the side of `x0` (an assumption, or the `+Infinity` remap), for an even `r`, and from `lead`'s numeric or assumed sign. Otherwise the reference form is kept: `Series[ArcTan[1/x], {x, 0, 1}]` = `(Pi/2) x Sqrt[x^-2] - x + O[x]^2`, `Series[ArcCoth[x], {x, 0, 1}]` = `-(Pi/2) x Sqrt[-x^-2] + x + ...`, `Series[ArcTan[1/x], {x, 0, 1}, Assumptions -> x < 0]` = `-Pi/2 - x + ...`.

**Logarithmic series at `x = 0` for special functions**: Some functions have a finite-radius series at the origin built around a single `Log[x]` branch term, with the log baked into the `x^0` coefficient. Naive Taylor-via-`D` cannot reach these (`f(0)` is infinite or the derivatives have poles), so they are emitted from dedicated identities:
- `Series[ExpIntegralEi[x], {x, 0, n}]` returns `EulerGamma + Log[x] + x + x^2/4 + x^3/18 + ... + O[x]^(n+1)`, i.e. `SeriesData[x, 0, {EulerGamma + Log[x], 1, 1/4, ..., 1/(n*n!)}, 0, n+1, 1]` (DLMF 6.6.2: `Ei(x) = EulerGamma + Log[x] + Σ_{k≥1} x^k/(k k!)`). The `EulerGamma + Log[x]` branch term occupies the `x^0` slot. With `Assumptions -> x < 0` the branch term becomes `EulerGamma + Log[-x]`.

**Generalized series in `Log[x]` at `x = 0`**: `LogIntegral[x] = Ei(Log[x])` has *no* ordinary Taylor (or Laurent/Puiseux) series at `x = 0`: as `x -> 0+`, `L = Log[x] -> -Infinity` drives it into Ei's asymptotic regime, so the result is a generalized series whose `x^1` coefficient is itself a series in `1/Log[x]`.
- `Series[LogIntegral[x], {x, 0, n}]` returns `x Σ_{k=0}^{2n+1} k!/Log[x]^(k+1) + O[x]^(n+1)`. For `n = 2` this is `((120 + 24 Log[x] + 6 Log[x]^2 + 2 Log[x]^3 + Log[x]^4 + Log[x]^5) x)/Log[x]^6 + O[x]^3`, matching the reference's `Assumptions -> x > 0` output. Since the only `x`-dependence is the prefactor `E^L = x`, every term carries exactly `x^1`; the coefficient slot is emitted as `Together[Σ k!/Log[x]^(k+1)]`. The reference's no-assumptions form additionally wraps this in a `Floor[Arg[...]]` branch discriminator (to track `Log[1/x]` vs `Log[x]` across the cut); Mathilda emits the principal `x > 0` form by default, or — with `Assumptions -> x < 0` — the `x < 0` form, where every `Log[x]` becomes `Log[-x]` and an additive `I Pi` (the `x^0` term, from `Log[x] = Log[-x] + I Pi`) leads the series: `I Pi + ((120 + 24 Log[-x] + ... + Log[-x]^5) x)/Log[-x]^6 + O[x]^3`.

**Internal padding for symbolic expansion points**: The engine computes series at a padded internal order (user order + 12 by default) so that intermediate Laurent/Puiseux operations don't lose accuracy. When the expansion point `x0` is not a literal number, padding is capped at 2 — at a symbolic point the series coefficients are themselves symbolic expressions (e.g. `Cosh[a]`, `Sinh[a]`), and the `O(N^2)` convolution inside `so_inv`/`so_div` would otherwise spin indefinitely on exponentially growing expression trees. This makes cases like `Series[Coth[x], {x, a, 1}]`, `Series[Tanh[x], {x, a, 1}]`, `Series[Sec[x], {x, a, 1}]`, and `Series[1/Cosh[x], {x, a, 1}]` terminate in milliseconds.

**Requested order is guaranteed at a numeric expansion point** (v0.6088).
- **Why it was needed.** The pad of 12 was a guess. Every order of pole that flows through `so_inv`/`so_mul` costs
  one order of relative precision: an `Apart`-merged denominator such as `e^7 + e^8`, or `1/e^k` squared up by
  `so_pow_int`. So a pole of order ≥ 7 used up the pad, and the expansion came back short of the requested O-term.
- **What went wrong.** `Series[Sqrt[(1+e)^2+e^6]/(e^7 (1+e)), {e,0,0}]` gave `1/e^7 + O[e]^-1`, and
  `SeriesCoefficient` read the missing `e^-1` coefficient as 0.
- **The fix.** `do_series_single` now measures any shortfall and re-expands with the pad widened by exactly that
  much, as many rounds as it takes (see "Any number of terms" below). The symbolic-centre pad stays tight on
  purpose; a symbolic centre pays for a wider expansion only when the first one is measurably short.
- **A related fix.** The single-term branch of `so_inv` no longer overstates the precision of a truncated monomial:
  its O-term moves to `order - 2 nmin`.

**Constant inputs**: If `f` is free of the expansion variable (e.g. `Series[0, {x, 0, 4}]`, `Series[Sin[y], {x, 0, 4}]`, `Series[a + b^2, {x, 0, 3}]`), `Series` returns `f` verbatim instead of wrapping it in a trivial `SeriesData`.

**Symbolic prefactors**: A factor of `x^alpha` with `alpha` symbolic (non-integer, non-rational) is pulled outside the expansion so the remaining body is expanded as an ordinary power series. For example, `Series[x^a Exp[x], {x, 0, 5}]` returns `x^a (1 + x + x^2/2 + x^3/6 + x^4/24 + x^5/120 + O[x]^6)` — a `Times[Power[x, a], SeriesData[...]]` at the expression level, so the `SeriesData` pretty-printer still renders the body and the outer `Times` decorates it with the symbolic prefactor.

**Expansion at regular points of `Arc*` heads**: When `so_apply_kernel_at_zero` can't apply (because the inner series constant `c` is not `0`), the engine falls back to naive Taylor via `D`. This makes `Series[ArcSin[x], {x, 1/2, 3}]`, `Series[ArcTan[x], {x, 2, 2}]`, `Series[ArcSinh[x], {x, 1, 2}]`, etc. work without special-casing each non-zero expansion point.

**Maxima-style algebraic fast paths**:
- **Monomial binomial** `(a + b x^m)^alpha` with `alpha` non-integer. The generic path factors out `a`, forms `u = (b/a) x^m`, and feeds `(1+u)^alpha` through Horner composition. When `u` is a single-term series (exactly one non-zero coefficient in `SeriesObj` terms) we skip the `O(N^2)` convolution and emit `binomial(alpha, k) * (b/a)^k` directly at exponent `k*m`. This covers `Sqrt[1+x]`, `(1 - x^2)^(1/2)`, `(1+x)^(-1/2)`, `(2 + 3x)^(1/3)`, `(1+x)^n` with symbolic `n`, and Puiseux bases like `(1+x^(1/2))^(1/2)`.
- **split-two-term probe** (`series_split_two_term` in `series.h`). Structural decomposition of `e` into `a + b*x^(p/q)` without running the full series-expansion pipeline. Feeds the Log fast path and the Apart gate; exposed for unit testing.
- **Log fast path**: when `arg` matches `a + b x^(p/q)` with `a, b` both free of `x` and `a != 1`, rewrite `Log[a + b x^c]` as `Log[a] + Log[1 + (b/a) x^c]` and let the `Log1p` kernel compose with a pure monomial. Maxima's `sp2log` uses the same identity.
- **Large Puiseux denominators.** The internal series is dense over its common exponent denominator: one slot per `1/q` step, so a large `q` costs slots in proportion. There is no fixed slot limit; the factors `t^(p/q)` of the expansion monomial (`x`, `x - x0`, or `1/x` at `Infinity`) are peeled off a product first whenever the grid would be fine (more than 65536 slots -- a strategy choice), the cofactor is expanded on its own grid, and its `SeriesData` is re-indexed onto the common denominator. A monomial is then one coefficient whatever `q` is: `Series[1/k^(1 + 10^-13), {k, Infinity, 4}]` is `SeriesData[1/k, 0, {1}, 10000000000001, 40000000000001, 10000000000000]`, and `Series[x^(1/1000000), {x, 0, 4}]` is `SeriesData[x, 0, {1}, 1, 4000001, 1000000]`. The O-term follows the ordinary convention (terms below `n + 1/D`). When the re-indexed list would be longer than 65536 slots, nearly all zeros, the peeled power stays a prefactor, as for a symbolic exponent: `Series[x^(1/1000000) Sin[x], {x, 0, 4}]` is `x^(1/1000000) (x - x^3/6 + O[x]^5)` -- a presentation choice between two complete answers; `SeriesData` arithmetic that would spread a few coefficients over that many slots likewise keeps the product as written. A grid that is intrinsically fine, such as `x^(1/1000000) + x` or `(x + x^2)^(1/1000000)`, is expanded densely: it costs time and memory in proportion to `q` (a few seconds and a list of 2000001 slots for `x^(1/1000000) + x` to order 2) but is not refused. A grid known up front to be fine skips straight to the peel, and with it the preprocessing (Apart treated `k^(1/100003)` as a generator of degree 100003 and did not finish). Only a grid that cannot exist is refused: a common denominator or an exponent past 64-bit integers reports `Series::pgrid`, and more slots than the machine's memory (or an active `MemoryConstrained`) can hold reports `General::nomem`.
- **Apart preprocessing**: if the input contains `Power[p(x), -n]` for `p` a polynomial in `x`, run `Apart[f, x]` to decompose into partial fractions before expanding. Composite denominators like `1/((1-x)(1-2x)(1-3x))` then break up into geometric-series pieces that hit the monomial fast path. Gated by a polynomial check so non-rational denominators (e.g. `1/(Exp[x] - 1 - x)`) bypass Apart and fall through to the generic `so_inv` path. Also skipped when the input carries an **irrational algebraic number** (a radical of a literal number such as `Sqrt[3]` or `(-1)^(1/3)`, a `Root`, an `AlgebraicNumber`): Apart treats such a constant as an independent transcendental, never applies `Sqrt[3]^2 = 3` in its partial-fraction linear solve, and its cost grows steeply with the denominator's degree. The double pole of `1/(1 + x^2 + x^4)^2` at `1/2 + I Sqrt[3]/2`, shifted to `w^2 (6 - 6 I Sqrt[3] + ...)` of degree 8, spent over 120 s in Apart; the direct `so_inv` inversion takes milliseconds.

**Branch-point expansion for inverse trig / hyperbolic heads** (reference-faithful). All eight `Arc*` heads expand at their branch points. Two mathematical families:

- **Family A — square-root branches** (derivative ~ `1/Sqrt[(x - x0) * linear]`): `ArcSin` / `ArcCos` at `x = ±1`; `ArcSinh` at `x = ±I`; `ArcCosh` at `x = ±1`. Output is a Puiseux series with `den = 2` and no `Log` term, wrapped as `f(x0) + (-1)^Floor[(Pi/2 - Arg[x - x0])/(2 Pi)] SeriesData[...]`; the `(-1)^Floor[...]` factor is `1` on the principal sheet near `x0` and flips the sign of the square root across the cut. Derived from the identities `ArcCos[1 - s] = Sqrt[2s] · Σ b_k s^k / (2k+1)`, `b_k = (2k)! / (8^k (k!)^2)`, `ArcSinh[σI + u] = σ·I·π/2 + 2 ArcSinh[Sqrt[u / (2σI)]]`, and the principal-branch `ArcCosh[1 + u] = 2 ArcSinh[Sqrt[u/2]]`.
- **Family B — logarithmic branches** (derivative has a simple pole at `x0`): `ArcTan` / `ArcCot` at `x = ±I`; `ArcTanh` / `ArcCoth` at `x = ±1`. Each head is, exactly, `base + L Log[X u] + (regular Log1p part)` with `u = x0 + q (x - x0) - x0` the inner series (`q` its linear coefficient) — e.g. `ArcTanh[1 + u] = (Log[2 + u] - Log[-u])/2`, `ArcTan[I + u] = I/2 (Log[2 - I u] - Log[I u])`, the principal-`Log` definitions the numeric kernels use, cuts included (`ArcTanh[2.] = 0.549 - I Pi/2`). The singular log is split as `Log[X q t] = Log[X q] + Log[t]`, exact for `t = x - x0 > 0`, so the constant carries `L Log[X q]` (the slope `q` matters: `ArcTanh[1 + 2 I t]` has constant `I Pi/4`). Off that ray the split jumps by `2 Pi I`, and the output carries the jump additively, as the reference writes it: `2 Pi I L K` with `K = -Ceiling[(Arg[X q] + Arg[x - x0] - Pi)/(2 Pi)]` (0 for `x - x0 > 0`). With `Assumptions -> x > x0` / `x < x0` the side is known and the constant is resolved directly, with no `Ceiling` term. Composed (nested) expansions use the `x - x0 > 0` sheet.

The handler fires when the inner series at `x0` is exactly `c + q (x - x0)` (constant plus linear, with `q ≠ 0`) and `c` matches the branch-point value. For nested cases (e.g. `Sin[ArcSinh[x]]` near `x = I`), composition is preserved by emitting a constant-inside `SeriesObj` instead of the wrapper.

Examples:

```mathematica
In[]:= Series[ArcSinh[x], {x, I, 3}]
Out[]= I Pi/2 + (-1)^Floor[(Pi/2 - Arg[x - I])/(2 Pi)] (
         (1 - I) Sqrt[x - I] + (1 + I)/12 (x - I)^(3/2)
         + (-3 + 3 I)/160 (x - I)^(5/2) + O[x - I]^(7/2) )

In[]:= Series[ArcTanh[x], {x, 1, 3}]
Out[]= -I Pi/2 + I Pi Ceiling[Arg[-1 + x]/(2 Pi)] + Log[2]/2 - Log[-1 + x]/2
         + (x - 1)/4 - (x - 1)^2/16 + (x - 1)^3/48 + O[x - 1]^4

In[]:= Series[ArcTanh[x], {x, 1, 1}, Assumptions -> x < 1]
Out[]= (I Pi/2 + Log[2]/2 - Log[-1 + x]/2) + (x - 1)/4 + O[x - 1]^2

In[]:= Series[ArcCosh[x + 1], {x, 0, 5}]
Out[]= (-1)^Floor[(Pi/2 - Arg[x])/(2 Pi)] (
         Sqrt[2] Sqrt[x] - Sqrt[2]/12 x^(3/2) + 3 Sqrt[2]/160 x^(5/2)
         - 5 Sqrt[2]/896 x^(7/2) + 35 Sqrt[2]/18432 x^(9/2) + O[x]^(11/2) )
```

`Normal[Series[ArcTanh[x], {x, 1, 3}]]` preserves the `Log[x - 1]` term and the branch correction — `Normal` collapses the inner `SeriesData` but the surrounding `Plus` passes through unchanged (matching the reference).

**Leading coefficients at an algebraic point are zero-tested.** Expanding about an algebraic point can leave a vanishing coefficient unreduced — `1 + x^2 + x^4` about `x0 = (-1)^(1/3)` has constant term `1 - (-1)^(1/3) + (-1)^(2/3)`, which is `0` (`x0^2 = x0 - 1`) though no evaluation rule says so. Every reader of a leading coefficient (series inverse, fractional power, `Log`) first zero-tests leading coefficients that are exact numeric constants but not literal numbers, so `Series[1/(1 + x^2 + x^4)^2, {x, (-1)^(1/3), -1}]` has its double pole and `Residue` at such a point is not `0`. Inexact coefficients are never tested (smallness is not zero), and a literal leading coefficient costs nothing.

**Naive-Taylor fallback**: For expansion points that are not branch points (e.g. `Series[ArcSinh[x], {x, 1 + I, 3}]`, `Series[ArcSin[x], {x, 1/2, 3}]`), `series_expand` falls back to naive Taylor via repeated `D`. The fallback caps iterations and bails out on `Infinity` / `Indeterminate` derivatives so unknown heads cannot spin the engine. The singularity probe **evaluates** the substituted `f^(k)(x0)` with arithmetic warnings muted before testing for infinities, so an *unevaluated* pole produced by the substitution (e.g. `f[1/x]` at `x = 0` becoming `f[1/0]`) collapses to `ComplexInfinity` / `Indeterminate` and is detected cleanly — it no longer spills a spurious `Power::infy: 1/0` to stderr before the guard fires. So heads with no recognised expansion at the requested point (e.g. `Series[Gamma[x], {x, Infinity, 2}]`) return unevaluated silently rather than with a stray warning.

```mathematica
In[1]:= Series[Exp[x], {x, 0, 10}]
Out[1]= 1 + x + 1/2 x^2 + 1/6 x^3 + 1/24 x^4 + 1/120 x^5 + 1/720 x^6 + 1/5040 x^7 + 1/40320 x^8 + 1/362880 x^9 + 1/3628800 x^10 + O[x]^11

In[2]:= Series[f[x], {x, a, 3}]
Out[2]= f[a] + Derivative[1][f][a] (x - a) + 1/2 Derivative[2][f][a] (x - a)^2 + 1/6 Derivative[3][f][a] (x - a)^3 + O[x - a]^4

In[3]:= Series[Cos[x]/x, {x, 0, 10}]
Out[3]= 1/x - 1/2 x + 1/24 x^3 - 1/720 x^5 + 1/40320 x^7 - 1/3628800 x^9 + O[x]^11

In[4]:= Series[Sqrt[Sin[x]], {x, 0, 10}]
Out[4]= Sqrt[x] - 1/12 x^(5/2) + 1/1440 x^(9/2) - 1/24192 x^(13/2) - 67/29030400 x^(17/2) + O[x]^(21/2)

In[5]:= Series[x^x, {x, 0, 4}]
Out[5]= 1 + Log[x] x + 1/2 Log[x]^2 x^2 + 1/6 Log[x]^3 x^3 + 1/24 Log[x]^4 x^4 + O[x]^5

In[6]:= Series[(1 + x)^n, {x, 0, 4}]
Out[6]= 1 + n x + 1/2 n (-1 + n) x^2 + 1/6 n (-2 + n) (-1 + n) x^3 + 1/24 n (-3 + n) (-2 + n) (-1 + n) x^4 + O[x]^5

In[7]:= Series[Sin[1/x], {x, Infinity, 10}]
Out[7]= 1/x - 1/(6 x^3) + 1/(120 x^5) - 1/(5040 x^7) + 1/(362880 x^9) + O[1/x]^11

In[8]:= Series[Sin[x + y], {x, 0, 3}, {y, 0, 3}]
Out[8]= y - 1/6 y^3 + O[y]^4 + (1 - 1/2 y^2 + O[y]^4) x + (-1/2 y + 1/12 y^3 + O[y]^4) x^2 + (-1/6 + 1/12 y^2 + O[y]^4) x^3 + O[x]^4

In[9]:= Series[{Sin[x], Cos[x], Tan[x]}, {x, 0, 5}]
Out[9]= {x - 1/6 x^3 + 1/120 x^5 + O[x]^6, 1 - 1/2 x^2 + 1/24 x^4 + O[x]^6, x + 1/3 x^3 + 2/15 x^5 + O[x]^6}
```

### Branch points, non-analytic heads and asymptotics (v0.7428–v0.7442)

Every expansion below is checked numerically on both sides of each cut and in
complex directions about the point.

- **Square-root branch points** of `ArcSin`, `ArcCos`, `ArcSinh`, `ArcCosh` carry
  the radical exactly as `Sqrt[K (x - x0)]/Sqrt[x - x0]` in the coefficients
  (`Series[ArcSin[x], {x, 1, 1}]` is `Pi/2 - Sqrt[2] Sqrt[1 - x] (x - 1)^(1/2)/
  Sqrt[-1 + x] + O[x - 1]^(3/2)`), a plain constant when `K > 0` or the side of `x0` is
  known; `f(x0)` sits inside the `SeriesData`, and the same expansion is used
  composed under another head (`2 ArcSin[x]`). `ArcCosh`, cut along the real
  axis at `-1` and at a zero of its argument, uses `Sqrt[z - 1]/Sqrt[1 - z]
  ArcCos[z]`.
- **Logarithmic branch points** (`ArcTanh`/`ArcCoth` at `+-1`, `ArcTan`/`ArcCot`
  at `+-I`) keep the sheet correction when composed; the `+-Pi/2` constant of
  `ArcCot[v]`, `ArcCoth[v]` follows a complex leading coefficient.
- **`Log` and fractional powers of `c + w`**, `c` a negative real and `w` a tail
  with non-real coefficients, follow the side of the cut through the locally
  constant unit `Sqrt[-1/P] Sqrt[P] = +-I` (`P` the tail up to its first
  non-real coefficient), a constant when the side is known. A residue read off
  such an expansion carries the unit too.
- `Exp`/`Sinh`/`Cosh` of a series whose constant holds `r Log[x - x0]` apply it
  as `(x - x0)^r` (`Series[Exp[Log[x] + x], {x, 0, 3}]` is `x + x^2 + x^3/2 +
  O[x]^4`).
- **Non-analytic heads.** `Abs`, `Sign`, `Re`, `Im`, `Conjugate`, `Arg` are kept
  as factors outside the series (`Series[Abs[x - 1] Exp[x], {x, 0, 3}]` is
  `Abs[-1 + x] (1 + x + x^2/2 + x^3/6 + O[x]^4)`) unless the assumptions make
  the argument real near `x0` with a known nonzero sign there. `Max`, `Min`,
  `Clip`, `Boole`, `Floor`, `Ceiling`, `Round`, `IntegerPart`, `FractionalPart`,
  `Mod`, `Quotient` expand on the branch they take at `x0` and decline at a jump,
  including a jump inside a `Piecewise`/`If` condition. A Taylor coefficient is
  never a `Derivative` of one of these heads.
- **New expansions.** `BesselJ`/`BesselI` of symbolic or fractional order at a
  zero of the argument (`x^n SeriesData[...]`, through
  `Hypergeometric0F1Regularized`, which also expands); symbolic powers of a
  vanishing base (`Series[Sin[x]^a, {x, 0, 4}]` is `x^a (1 - a x^2/6 + ...)`);
  `LogGamma` at `0`; `PolyLog[2, u]` at `u = 1`; `LogIntegral` at `1`; Stirling
  expansions at `Infinity` of products of `Gamma`, `Factorial`, `Pochhammer`,
  `Binomial` (`Gamma[x]` is `E^(x (-1 + Log[x])) (Sqrt[2 Pi] Sqrt[1/x] + ...)`);
  `Gudermannian`, `Haversine`, `DawsonF`, `BarnesG` and their inverses through
  their new derivative rules.
- **Truncated sums** (`Zeta` at its pole, `WeierstrassP`, Kelvin, `ExpIntegralE`,
  `BesselY`) count their terms from the valuation of the inner argument, so a
  Puiseux argument such as `x^(1/4)` no longer loses terms; `Zeta` at `0` gives
  `Derivative[k][Zeta][0]/k!` past `k = 3` instead of zeros.
- **At `+-Infinity`** the series variable is always `1/x` with coefficients free
  of `x`; exponential and trigonometric prefactors stay outside
  (`Series[ExpIntegralEi[2 x], {x, Infinity, 3}]` is `E^(2 x) (1/(2 x) + ...)`),
  and the reflection to `-Infinity` substitutes into the coefficients too
  (`Series[ArcSinh[x], {x, -Infinity, 4}]` has the constant `-Log[2] + Log[-1/x]`).
  `Erf`, `Erfc` and the Fresnel integrals keep their exponential or oscillatory
  tails; `Tanh` is `+-1 + O[1/x]^(n+1)`. The hand-written expansions need
  constant parameters (`BesselJ[x, x]` stays unevaluated); `BesselJ`/`BesselY`
  at order 1 state their `O(x^-3/2)` error; `BesselK[nu, c x]` at `0` and
  `CosIntegral`/`CoshIntegral` at `0` use the principal branch on the whole cut
  plane.
- **Driver.** A short expansion widens its internal order (symbolic centres
  included) until the requested order is reached; the leading-term form and an
  expansion whose denominator vanishes to the whole internal order derive the
  order they need from a valuation (`Series[x^13/(1 - x), x -> 0]` is
  `x^13 + O[x]^14`, `Series[1/(x^20 + x^21), {x, 0, 0}]` is the Laurent series
  from `x^-20`; see "Any number of terms"). Multivariate `Series` expands the
  inner variables whatever shape the outer result has. `ComplexInfinity` and
  complex `DirectedInfinity` centres expand a rational function in `1/x` and
  otherwise stay unevaluated. There is no order limit (`Series::ordlim` is
  gone): an order the machine cannot hold reports `General::nomem`. A series
  about a complex point prints its base with the centre's signs (`x - 1 - I`).

### Any number of terms

`Series` returns as many terms as it is asked for. No fixed ceiling refuses an
order, truncates a kernel, or lowers the `O`-term: an expensive expansion runs
and takes longer, and `TimeConstrained` / `MemoryConstrained` are the way to
bound it (every long loop polls them, so
`TimeConstrained[Series[Exp[x], {x, 0, 10^7}], 1]` returns `$Aborted` within
about a second, and `MemoryConstrained[Series[Exp[x], {x, 0, 10^8}], 10^8]`
aborts up front).

- **Removed limits.** The dense-grid maximum of 65536 slots behind
  `Series::ordlim` (`Series[Exp[x], {x, 0, 10^5}]` was refused); the
  symbolic-inverse size budget that stopped early and moved the `O`-term down;
  the 1024-term and order-200 gates of the truncated-sum rewrites (`Zeta` at its
  pole, `WeierstrassP`, `BesselY`, `KelvinKer`/`Kei`, `ExpIntegralE`); the
  4096-term limit of `f[SeriesData]` composition; the 20-term limit of
  Taylor-via-`D` and of the outer Taylor composition (they returned fewer terms
  than requested); the 40-term limit of the `MeijerG` Slater sum (the series
  built from it had wrong coefficients past `x^40`); the round limits and the
  work budget of the widening loops; `SeriesCoefficient`'s bounded
  re-expansion.
- **Widening.** A measured shortfall widens by exactly the shortfall. A
  denominator (or fractional-power base) that vanishes to the whole internal
  order, and a leading-term call whose coefficients are all zero, derive the
  needed order from the valuation of that part alone: products, powers and
  compositions add and multiply valuations, `F[u]` with `u -> 0` has the
  valuation of `u` times the order of the zero of `F`, and a sum whose terms all
  depend on `x` only through one inner expression `w` (a composition `g[f[x]]`
  written out as a sum) has `m v(w)`, `m` the valuation of the sum as a function
  of `w`. The deep cancellation `f[g[x]]/g[f[x]]` of the ISSAC '97 family, whose
  denominator vanishes to `x^165`, widens to that order in one step. Only when
  no valuation can be derived does the order double.
- **Termination.** An expression analytic at the point (or Laurent or Puiseux
  there) and not identically zero has a finite valuation, so the widening
  reaches it. An identically zero expression is settled by the zero test after
  the first blind round: `Series[Sin[x]^2 + Cos[x]^2 - 1, x -> 0]` is `0`, and
  `1/(Sin[x]^2 + Cos[x]^2 - 1)` stays unevaluated at once. An essential
  singularity (`Exp[-1/x^2]`) declines structurally and never widens. A
  shortfall that does not shrink between two rounds (a kernel whose series is
  inherently finite) keeps its honest `O`-term.
- **Strategy thresholds that remain** choose between complete methods and never
  change the answer: the plain versus polynomial-numerator recurrence of the
  symbolic inverse, the numeric (`series_numeric.c`, up to order 4096) versus
  exact path for inexact input, and the 65536-slot peel / presentation choice
  for fine Puiseux grids.
- **Speed at large orders.** Rational compositions with `Exp`, `Log`, `Sin`,
  `Cos`, `Tan`, `Sinh`, `Cosh`, `Tanh`, `ArcTan`, `ArcTanh`, `ArcSin`,
  `ArcSinh` use FLINT's Newton-iteration series functions instead of a kernel
  composition; repeated subexpressions are expanded once per call (a memo keyed
  by expression and order); the symbolic inverse runs on FLINT multivariate
  polynomials over the coefficients' symbols and kernels.

### Exact arithmetic over Q

When every coefficient is a rational number -- a polynomial or rational
function with rational coefficients, the elementary functions at `0` and their
compositions -- products, inverses, integer powers and compositions with
`Exp`/`Sin`/`Cos`/`Sinh`/`Cosh`/`ArcTan`/... run as truncated polynomial
arithmetic over Q (FLINT `mullow`, `inv_series`, `pow_trunc`,
`compose_series`). `Series[(x + 1)^2000 (x^2 + x + 1)^1000 (x^4 + x^3 + x^2 +
x + 1)^500, {x, 0, 3000}]` takes about the time of `Expand` of the same
product, and `Series[f[x], {x, 0, 25}]` for a sum of twelve 3-fold Sin/Tan/
Sinh/Tanh compositions about 30 ms. An expanded polynomial at `0` is read off
as its coefficient list, and a rational function over Q is expanded directly
rather than through `Apart`. Series inversion is exact to the requested order
(`SeriesCoefficient[Series[1/(1 - x - x^2), {x, 0, 100}], 100]` is
`Fibonacci[101]`), symbolic coefficients included: past a short expansion, or
once the plain recurrence's unexpanded coefficients start to nest, the
numerators `c_k = b_k a0^(k+1)` are computed as canonical polynomials (on FLINT
multivariate polynomials when every coefficient is a polynomial over Q in
symbols and kernels), so `Series[1/(1 + a x + b x^2 + Sin[x]), {x, 0, 200}]`
has all 201 terms.

### Branch switches (unreleased: c-c3)

- Series does not Taylor-expand at a point where its argument switches branch (a
  `Sign`, `UnitStep`, `HeavisideTheta`, `Ramp` or `Arg` argument vanishes there, `Max`/`Min`
  arguments meet, a `Piecewise`/`If`/`Which`/`Boole` condition is on its boundary):
  `Series[Piecewise[{{x, x > 0}}, 0], {x, 0, 3}]` stays unevaluated.
- Under a sign assumption `Arg` of a real argument is `0` or `Pi`, and `ArcSinh` at an
  infinite argument uses the branch of that sign:
  `Series[ArcCsch[x], {x, 0, 1}, Assumptions -> x < 0] = -Log[2] + Log[-x] + O[x]^2`.

## Normal
Converts a `SeriesData` back into an ordinary expression by dropping its O-term.
- `Normal[expr]`

**Features**:
- `Protected`.
- Returns the Plus of the coefficient-times-power terms (zero coefficients skipped). For non-`SeriesData` input, `Normal` is the identity.
- A `SeriesData[x, Infinity, ...]` (or `-Infinity`) written out by hand is in powers of `1/x`: `Normal[SeriesData[x, Infinity, {1, 2}, 1, 3, 1]]` is `1/x + 2/x^2` (it was `Indeterminate`, from powers of `x - Infinity`; audit SeriesData#4).
- `Normal[SparseArray[...]]` gives the dense nested List the specification
  denotes (see [SparseArray](data-structures.md#sparsearray)), at any depth.
- Recurses through the whole expression, dropping the O-term of **every** `SeriesData` at any depth. This matters for expansions around `+-Infinity`, whose `SeriesData` is wrapped inside `Plus`/`Times` (e.g. the trig- or exponential-prefactored asymptotic forms of `BesselJ`, `BesselY`, `BesselK`, `BesselI`, `AiryAi`, `AiryBiPrime`); the surrounding factors are preserved and recombined by the evaluator.

```mathematica
In[1]:= Normal[Series[Exp[x], {x, 0, 5}]]
Out[1]= 1 + x + x^2/2 + x^3/6 + x^4/24 + x^5/120

In[2]:= Normal[a + b]
Out[2]= a + b

In[3]:= Normal[Series[BesselJ[0, x], {x, Infinity, 2}]]
Out[3]= Sqrt[2/Pi] Sqrt[1/x] Cos[1/4 Pi - x] - 1/8 Sqrt[2/Pi] (1/x)^(3/2) Sin[1/4 Pi - x]

In[4]:= Normal[SparseArray[{1 -> a, 3 -> b}, 4]]
Out[4]= {a, 0, b, 0}
```

**Wave 4 G8.** `Normal[ConditionalExpression[v, c]]` is v. Series of a Jacobi quotient function (JacobiNS, JacobiCS, JacobiDS, ...) expands it as the quotient of JacobiSN / JacobiCN / JacobiDN, so a pole gives its Laurent series.

**Wave 5 (2026-11).** `Normal[e, SeriesData]` converts only the `SeriesData` objects in `e`.

## SeriesCoefficient
Gives the coefficient of `(x - x0)^k` in the power-series expansion of `f`.
- `SeriesCoefficient[f, {x, x0, k}]`
- `SeriesCoefficient[series, n]`: the coefficient of `(x - x0)^n` in an existing
  `SeriesData`; `SeriesCoefficient[series, {n1, n2, ...}]` for a nested
  (multivariate) series (v0.6144).

**Features**:
- `SeriesCoefficient[f, {x, x0, k}]` never reads `0` at or past the O-term of
  the expansion it computes: it re-expands at a higher order until the
  coefficient is determined, and stays unevaluated only if a retry gains nothing (v0.7432;
  `SeriesCoefficient[1/Sin[x - a]^6, {x, a, 0}]` is `191/945`, it was `0`).
  Several specs are evaluated one level at a time, and the call stays
  unevaluated if a level does. The index may be rational
  (`SeriesCoefficient[Sqrt[x] + x, {x, 0, 1/2}]` is `1`), the point may be
  `Infinity`, `f` may be a `SeriesData` in the same variable and point, and the
  `Assumptions` option is passed to `Series`.
- On a `SeriesData` the coefficient is read directly: `0` below the first term
  or off the series' exponent grid (an integer `n` in a Puiseux series in
  `x^(1/2)`), `Indeterminate` at or past the `O`-term.
  `SeriesCoefficient[Series[Exp[Sin[x]], {x, 0, 10}], 8]` is `31/5760`, and `11`
  gives `Indeterminate`. A plain expression with a bare index
  (`SeriesCoefficient[x + x^2, 2]`) is not a series and stays unevaluated, as
  in the reference.
- `Protected` only; the arguments are evaluated and the expansion variable must be
  a symbol (see `Series` above — the same `ivar` decline applies, under the head
  `SeriesCoefficient`).
- Computed by expanding with `Series` and extracting the `k`-th coefficient from
  the resulting `SeriesData`; general for any head `Series` can expand, with a
  concrete integer index `k` and a finite expansion point.
- Composite results (a prefactor times a `SeriesData`, e.g. asymptotic
  expansions at Infinity) are left unevaluated; the symbolic-index general term
  (a Piecewise) is not produced.

```mathematica
In[1]:= SeriesCoefficient[BesselJ[0, x], {x, 0, 4}]
Out[1]= 1/64

In[2]:= SeriesCoefficient[Exp[x], {x, 0, 5}]
Out[2]= 1/120
```

**Special compositions (2026-11).** `Zeta[u]` with `u(x0) = 1` expands
through the Laurent series that defines the Stieltjes constants, composed
through `u` (`Series[Zeta[1 + Sin[x]], {x, 0, 1}]` is `1/x + EulerGamma + (1/6
- StieltjesGamma[1]) x + O[x]^2`; `Zeta[1 + 1/n]` at `n -> Infinity`).
`HarmonicNumber[x]` at `Infinity` is `Log[x] + EulerGamma + 1/(2x) -
Sum B_(2k)/(2k) x^(-2k)`. `BesselJ[n, u]` / `BesselI[n, u]` (`n` a literal
integer) with `u(x0) = 0` compose their defining power series through `u`
instead of differentiating the composite (`Series[BesselJ[1, Sin[x]], {x, 0,
5}]` is `x/2 - 7/48 x^3 + 73/1920 x^5 + O[x]^6`). `Exp` and `Log` of a series
whose coefficients are not all rational (`Log[2]`, `Pi`, parameters) use the
O(n^2) recurrences of `E' = u' E` and `(1 + v) L' = v'`, each coefficient
expanded in packed FLINT arithmetic, in place of composing the kernel:
`Series[((2^x + 3^x + 5^x)/3)^(1/x), {x, 0, 4}]` takes 0.25 s (it took 24 s).

## InverseSeries
- `InverseSeries[s]` gives the series of the inverse function of a power series
  `s = a0 + a1 (x - x0) + ...` with `a1 != 0`, to the same order, by reversion:
  `a1 b_n = [n == 1] - [z^n] s~(g_(n-1)(z))`. The result is in powers of `x - a0` and starts
  at `x0`: `InverseSeries[Series[Sin[x], {x, 0, 7}]]` is the `ArcSin` series,
  `InverseSeries[Series[Exp[x], {x, 0, 4}], y]` the `Log[y]` series about `y = 1`.
  `InverseSeries[s, y]` names the variable. A leading exponent `p/q` other than 1
  (`a1 == 0`, or a Puiseux series) gives a Puiseux inverse: with `tau = t^(1/q)`,
  `r = (s - a0)^(1/p)` is a power series in `tau` of valuation 1 (the root taken
  with the `t`-power split off), its reversion `R` gives `t = R(u)^q` at
  `u = (y - a0)^(1/p)`. `InverseSeries[Series[x^2 + x^3, {x, 0, 6}]]` is
  `Sqrt[x] - x/2 + 5/8 x^(3/2) - x^2 + 231/128 x^(5/2) + O[x]^3`. The O-term is the
  exact one; where the reference stops earlier (`Sqrt[x] + x + O[x]^(5/2)`: the
  reference gives `x^2 - 2 x^3 + O[x]^4`) the terms it gives agree. `Protected`.

## ComposeSeries
- `ComposeSeries[s1, s2, ...]` composes power series: the variable of `s1` is
  replaced by `s2`, whose variable is replaced by `s3`, and so on (the same
  composition as substituting a series for a `SeriesData` variable).
  `ComposeSeries[Series[Sin[x], {x, 0, 5}], Series[t + t^2, {t, 0, 5}]]` is
  `t + t^2 - t^3/6 - t^4/2 - 59/120 t^5 + O[t]^6`. An inner series whose
  constant term is not the outer expansion point leaves the call unevaluated
  with `SeriesData::scmp`. Coefficients of the outer series that depend on its
  variable are substituted too (v0.7442):
  `ComposeSeries[Series[x Log[x], {x, 0, 3}], Series[t^2 + t^3, {t, 0, 4}]]` is
  `Log[t^2] t^2 + (1 + Log[t^2]) t^3 + t^4/2 + O[t]^5`; a coefficient that does
  not become a series or a constant leaves the call unevaluated. `Protected`.
