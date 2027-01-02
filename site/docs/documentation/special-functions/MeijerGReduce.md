# MeijerGReduce

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MeijerGReduce[expr, x]`**

rewrites expr in terms of Inactive\[MeijerG\]\[{{a1..an}, {an+1..ap}},

<details>
<summary>Notes</summary>

{{b1..bm}, {bm+1..bq}}, w\] (argument c x) or Inactive\[MeijerG\]\[alist, blist, w, r\] (argument c x^(1/r), w = c^r x), valid for x \> 0. Sums are mapped, constants and powers of x stay outside, and each other factor of a product becomes its own G (exp, trig, hyperbolic, Log, ArcTan/ArcCot, powers of 1 + c x^q, UnitStep\[1 - x\], Bessel J/Y/I/K, Struve H, Erf/Erfc, Ei/E\_n, Si/Ci, Fresnel S/C, Gamma\[a, x\], EllipticK/E). Factors with no G form are kept; returns unevaluated when none has one. Activate gives back an expression equal to expr.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= MeijerGReduce[x^2 BesselJ[0, x] + Log[1 + a x], x]
Out[1]= Inactive[MeijerG][{{1, 1}, {}}, {{1}, {0}}, a x] + x^2 Inactive[MeijerG][{{}, {}}, {{0}, {0}}, 1/2 x, 1/2]

In[2]:= MeijerGReduce[E^(-x) BesselJ[0, x], x]
Out[2]= Inactive[MeijerG][{{}, {}}, {{0}, {}}, x] Inactive[MeijerG][{{}, {}}, {{0}, {0}}, 1/2 x, 1/2]

In[3]:= Activate[MeijerGReduce[ArcTan[x], x]] /. x -> 0.7
Out[3]= 0.610726
```

### Worked examples (1)

```mathematica
In[4]:= Sin[Sqrt[x]]
Out[4]= Sin[Sqrt[x]]
```

### Applications (8)

An argument c x^2 uses the four-argument form with w = x/2 and exponent 1/2

```mathematica
In[5]:= MeijerGReduce[Sin[x], x]
Out[5]= Sqrt[Pi] Inactive[MeijerG][{{}, {}}, {{1/2}, {0}}, 1/2 x, 1/2]
```

A fractional power keeps the three-argument form

```mathematica
In[6]:= MeijerGReduce[Sin[Sqrt[x]], x]
Out[6]= Sqrt[Pi] Inactive[MeijerG][{{}, {}}, {{1/2}, {0}}, 1/4 x]
```

Sums map term by term, and powers of x stay outside

```mathematica
In[7]:= MeijerGReduce[x^2 BesselJ[0, x] + Log[1 + a x], x]
Out[7]= Inactive[MeijerG][{{1, 1}, {}}, {{1}, {0}}, a x] + x^2 Inactive[MeijerG][{{}, {}}, {{0}, {0}}, 1/2 x, 1/2]
```

A constant part of an exponent is split off

```mathematica
In[8]:= MeijerGReduce[E^(2 + 3 x), x]
Out[8]= E^2 Inactive[MeijerG][{{}, {}}, {{0}, {}}, -3 x]
```

A binomial times the unit step is a single G

```mathematica
In[9]:= MeijerGReduce[(1 - x)^(a - 1) UnitStep[1 - x], x]
Out[9]= Gamma[a] Inactive[MeijerG][{{}, {a}}, {{0}, {}}, x]
```

Activation recovers BesselK[0, 1.]

```mathematica
In[10]:= Activate[MeijerGReduce[BesselK[0, 2 x], x]] /. x -> 0.5
Out[10]= 0.421024
```

A numeric round-trip check

```mathematica
In[11]:= Activate[MeijerGReduce[ArcTan[x], x]] - ArcTan[x] /. x -> 0.7
Out[11]= 0.0
```

A constant times a power of x is returned unchanged

```mathematica
In[12]:= MeijerGReduce[3 x^2, x]
Out[12]= 3 x^2
```

## Algorithm

meijer_g.c -- MeijerG, the Meijer G-function, for Mathilda.

```text
  MeijerG[{{a1..an},{an+1..ap}}, {{b1..bm},{bm+1..bq}}, z]
  MeijerG[{{a1..an},{an+1..ap}}, {{b1..bm},{bm+1..bq}}, z, r]
```

defined by the Mellin-Barnes integral

```text
           r    /  prod_{j<=m} G(b_j+rs) prod_{j<=n} G(1-a_j-rs)
  G  =  ------  |  ------------------------------------------------ z^-s ds
        2 pi i  /  prod_{j>n} G(a_j+rs) prod_{j>m} G(1-b_j-rs)
```

(G = Gamma; r = 1 is the ordinary G-function). Substituting t = r s shows MeijerG[a, b, z, r] = MeijerG[a, b, w] with log w = log z / r: w lives on the Riemann surface of the log, and for r < 1 it leaves the principal sheet when |arg z| > r pi. The numeric paths carry log w; a closed-form rewrite that hands Power[z, 1/r] to a function with a cut (U, BesselK, the Bessel normalisation, a 2F1 continued past its circle) is made only where the principal power is that w (mg_sheet_ok, mg_pq_symbolic_ok).

Evaluation order in builtin_meijer_g:

```text
  1. validate: 3 or 4 arguments (else hdiv + argt), each parameter argument a
     pair of Lists (else hdiv); r == 1 drops to the 3-argument form;
  2. buffer z (NDArray / packed List): the machine kernel over the buffer;
     a plain List z threads element-wise (MeijerG is not Listable: its first
     two arguments ARE lists);
  3. canonical order: each of the four parameter groups sorted (the function
     is symmetric within a group), as the reference system does;
  3b. Gamma-pair cancellation: equal parameters in opposite groups drop out
     (mg_cancel_pairs); hdiv when that leaves m = n = 0;
  4. consistency: m = n = 0, or some a_k - b_j (k <= n, j <= m) a positive
     integer (the contour cannot separate the two pole families): hdiv;
  5. machine-precision call: sf_mg_eval (sf_machine_meijerg.c), the helper
     shared with the buffer and Compile[] surfaces, before any exact rewrite;
  6. arbitrary precision (any MPFR leaf, all leaves numeric): the arb Slater
     engine (flint_num_meijerg), at the minimum input precision;
  6b. p == q and an exact (or MPFR +-1) z on the unit circle where G has no
     value (sf_mg_unit_undefined): Indeterminate;
  7. z = 0: 0, a finite value, or ComplexInfinity where the expansion decides;
  8. automatic reduction to simpler functions (see mg_try_reduce);
  9. otherwise unevaluated.
```

Memory contract: the builtin takes ownership of res but must not free it.

## Implementation notes

**Algorithm.** `builtin_meijer_g_reduce` checks for two arguments (otherwise `builtin_arg_error`) and a symbol second argument. On the first call it lazily loads `RoachIntegrate.m` (`mathilda_lazy_load_module`, once per symbol-table generation), then evaluates `Roach`MeijerGReduce[expr, x]` with messages suppressed and the `Check[]` fired-count restored. A `$Failed` or self-returning result leaves the call unevaluated. The package function replaces `UnitStep[1 - x]` by the inert indicator `Roach`Ind0[x]` and splits sums term by term. `Roach`mgTerm` splits each product: constants and powers of `x` stay outside, `E^(a + b x + ...)` is split into exponentials, and every other factor is converted on its own. An indicator is first merged into a factor that has a joint G form. `Roach`mgFactor` / `Roach`mgWhole` look the factor up in `Roach`GForm1`, the function -> G table of Prudnikov, Brychkov and Marichev used by `Integrate[..., Method -> "Roach"]`, and take a positive integer power of a convertible factor as that power of its G. `Roach`mgInactive` writes each G term as `C Inactive[MeijerG][...]`: three arguments for an argument `c x`; four arguments `w, 1/q` with `w = c^(1/q) x` when `q` is an integer and `w^q = c` checks exactly; otherwise three arguments at `c x^q`. `Roach`CQ` reads `{c, q}` off an argument of the form `c x^q`.

**Data structures.** Plain `Expr` rewriting in the `.m` package. Each table entry returns a list of `Roach`g[C, {an, ap}, {bm, bq}, c, q]` terms, which are rendered at the end; the indicator is a private inert head.

**Complexity / limits.** The cost is linear in the number of factors, plus the `Together`/`Simplify`/`PowerExpand` probes `Roach`CQ` runs on each argument. Coverage is exactly the `Roach`GForm1` table (exponential, trigonometric and hyperbolic functions, `Log[1 + c x^q]`, `ArcTan`/`ArcCot`, binomials, `Erf`/`Erfc`, exponential and trigonometric integrals, `Fresnel*`, incomplete `Gamma`, the four Bessel functions, `StruveH`, `EllipticK`/`EllipticE`). A factor outside it is kept as it is, and an expression with no convertible factor stays unevaluated. The rewrite is valid for `x > 0`.

**Attributes:** `Protected`.

## References

**See also:** [Exp](../../elementary-functions/Exp/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/), [Sinh](../../elementary-functions/Sinh/), [Cosh](../../elementary-functions/Cosh/), [ArcTan](../../elementary-functions/ArcTan/), [ArcCot](../../elementary-functions/ArcCot/), [Erf](../../special-functions/Erf/)

- A. P. Prudnikov, Yu. A. Brychkov and O. I. Marichev, *Integrals and Series*, vol. 3 (Gordon and Breach, 1990), sec. 8.4.
- Source: [`src/special_functions/meijer_g.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/meijer_g.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_meijergreduce.c`](https://github.com/stblake/mathilda/blob/main/tests/test_meijergreduce.c)

## Notes & additional examples

### Notes

- `MeijerGReduce[expr, x]` writes `expr` in terms of `Inactive[MeijerG]` for `x > 0`. `Activate` turns the result back into `MeijerG`, which evaluates to the original function there.
- In a product, each transcendental factor becomes its own G function, so a product of two such factors is a product of two G functions, not one fused G.
- The table is the one `Integrate[..., Method -> "Roach"]` decomposes integrands with, so the two cannot drift apart. A factor with no entry is left as it is. When no factor converts (for example `MeijerGReduce[foo[x], x]`) the call stays unevaluated, and so does a non-symbol second argument.
- Attributes: `Protected`.
