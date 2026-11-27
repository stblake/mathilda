# FunctionExpand

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FunctionExpand[expr]`**

expands special functions in expr into simpler ones. MeijerG becomes

**`PolyLog[n, w]`**

at an exact root of unity w = E^(I Pi r) (integer n \>= 2)

**`PolyLog[2, z], z an exact number one anharmonic map (1 - z, 1/z,`**

**`Log[w]`**

and Log\[1 + w\] become I Pi r and Log\[2 Cos\[Pi r/2\]\] + I Pi r/2;

**`PolyGamma[m, 1/2 | 1/4 | 3/4]`**

uses Zeta, Catalan and Pi where closed.

**`FunctionExpand[expr, assum]`**

accepts assumptions (not yet used).

<details>
<summary>Notes</summary>

BesselK / HypergeometricU where its shape (in z or 1/z) is one, else its Slater expansion (HypergeometricPFQ terms, named where a term has a classical form); p == q with m + n \<= p gives a Piecewise of the inner (|z| \< 1) and outer (|z| \> 1) expansions; the log case is left alone. becomes Re + I Im in Pi^n, Zeta\[n\], Catalan, or PolyGamma terms; z/(z - 1), ...) from such a w, 1/2 or 2, is closed by the reflection, Landen and inversion formulas (PolyLog\[2, (1 + I)/2\], PolyLog\[2, 1 + I\]);

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= FunctionExpand[MeijerG[{{1/2,1},{3,4}},{{1/5},{}},z]]
Out[1]= 1/12 Sqrt[Pi] Gamma[1/5] HypergeometricPFQ[{1/5}, {1/2, 3, 4}, 1/z] - (256 Gamma[7/10] HypergeometricPFQ[{7/10}, {3/2, 7/2, 9/2}, 1/z])/(1575 Sqrt[Pi] Sqrt[z])

In[2]:= FunctionExpand[Sin[x] + MeijerG[{{},{}},{{0},{}},z]]
Out[2]= E^(-z) + Sin[x]

In[3]:= FunctionExpand[MeijerG[{{},{2}},{{1/2,3/2},{}},z]]
Out[3]= MeijerG[{{}, {2}}, {{1/2, 3/2}, {}}, z]
```

### Worked examples (1)

```mathematica
In[4]:= Log[1/n]
Out[4]= Log[1/n]
```

### Applications (7)

A MeijerG that does not reduce on its own becomes its Slater sum of 2F2s

```mathematica
In[5]:= FunctionExpand[MeijerG[{{1},{2}},{{1/5,2/3},{4}},z]]
Out[5]= (z^(1/5) Gamma[1/5] Gamma[7/15] HypergeometricPFQ[{1/5, -4/5}, {8/15, -14/5}, -z])/(Gamma[-14/5] Gamma[9/5]) + (z^(2/3) Gamma[-7/15] Gamma[2/3] HypergeometricPFQ[{2/3, -1/3}, {22/15, -7/3}, -z])/(Gamma[-7/3] Gamma[4/3])
```

The expansion agrees with the arb value of the MeijerG

```mathematica
In[6]:= {N[FunctionExpand[MeijerG[{{1},{2}},{{1/5,2/3},{4}},z]] /. z -> 2, 20], N[MeijerG[{{1},{2}},{{1/5,2/3},{4}},2], 20]}
Out[6]= {-2.0758904683947045901, -2.0758904683947045901}
```

With p > q the expansion is in 1/z

```mathematica
In[7]:= FunctionExpand[MeijerG[{{1/2,1},{3,4}},{{1/5},{}},z]]
Out[7]= 1/12 Sqrt[Pi] Gamma[1/5] HypergeometricPFQ[{1/5}, {1/2, 3, 4}, 1/z] - (256 Gamma[7/10] HypergeometricPFQ[{7/10}, {3/2, 7/2, 9/2}, 1/z])/(1575 Sqrt[Pi] Sqrt[z])
```

Acts on subexpressions; other heads are left alone

```mathematica
In[8]:= FunctionExpand[Sin[x] + MeijerG[{{},{}},{{0},{}},z]]
Out[8]= E^(-z) + Sin[x]
```

The log case has no pFq Slater sum and stays

```mathematica
In[9]:= FunctionExpand[MeijerG[{{},{2}},{{1/2,3/2},{}},z]]
Out[9]= MeijerG[{{}, {2}}, {{1/2, 3/2}, {}}, z]
```

Only MeijerG is expanded so far

```mathematica
In[10]:= FunctionExpand[Gamma[1/2 + n]]
Out[10]= Gamma[1/2 + n]
```

Likewise: no Struve elementary forms yet

```mathematica
In[11]:= FunctionExpand[StruveH[1/2, z]]
Out[11]= Sqrt[2]/(Sqrt[Pi] Sqrt[z]) - (Sqrt[2] Cos[z])/(Sqrt[Pi] Sqrt[z])
```

## Algorithm

functionexpand.c -- FunctionExpand for Mathilda.

```text
  FunctionExpand[expr]
  FunctionExpand[expr, assum]
```

expands special functions in expr into simpler ones, bottom-up. The rules:

```text
  MeijerG   -> named functions (meijer_g.c, meijerg_function_expand): the
               BesselK / HypergeometricU shapes in z or 1/z, else the named
               Slater expansion, else for p == q, m + n <= p a Piecewise of
               the inner and outer expansions. A log case is left alone.

  PolyLog[n, w], integer n >= 2, w = E^(I Pi r) an exact root of unity
               (r rational, written with I, -1, (-1)^r, E^(I Pi r) and
               products of them):  Li_n(w) = R + I S, with x = r/2 mod 1,
      - the "Bernoulli part" (R for even n, S for odd n) always closed:
            Li_n(e^{2 pi i x}) + (-1)^n Li_n(e^{-2 pi i x})
                = -(2 pi i)^n B_n(x) / n!            (0 <= x <= 1);
      - the "Clausen part" (R for odd n, S for even n) as a multiple of
        Zeta[n] when the cosine values are rational (q = den x in
        {1, 2, 3, 4, 6}: Ramanujan sums,  sum_k c_q(k)/k^n =
        Zeta[n] sum_{d|q} mu(q/d) d^{1-n}, shared by the phi(q) <= 2
        primitive p); S = +-Catalan for n = 2, q = 4; else by the Hurwitz
        decomposition  q^{-n} sum_{j=1..q} f(2 pi j p/q) zeta(n, j/q)  with
        zeta(n, a) = (-1)^n PolyGamma[n-1, a]/(n-1)!.
    Conjugate pairs therefore cancel their imaginary parts exactly:
    PolyLog[3, I] + PolyLog[3, -I] -> -3 Zeta[3]/16.

  PolyLog[2, 2] = Pi^2/4 - I Pi Log[2] and PolyLog[3, 2] = 7/8 Zeta[3] +
               Pi^2/4 Log[2] - I Pi Log[2]^2/2 (inversion formula; PolyLog's
               own branch, Im < 0 on the cut).

  PolyLog[2, z], z an exact number one anharmonic map (1 - z, 1/z,
               z/(z - 1), ...) away from a root of unity, 1/2 or 2:
               Li_2((1 + I)/2) = 5 Pi^2/96 - Log[2]^2/8 + I (Catalan -
               Pi Log[2]/8), Li_2(1 + I), Li_2(1/2 - I/2), ...

  Log[w] -> I Pi r and Log[1 + w] -> Log[2 Cos[Pi r/2]] + I Pi r/2
               (-1 < r < 1) for the same roots of unity w.
```

Everything else is left as it is. The assumptions argument is accepted for compatibility and not yet used.

fe_reduce_definite_result (functionexpand.h) applies the same machinery as the final pass of a definite Integrate.

Memory contract: the builtin takes ownership of res but must not free it.

## Implementation notes

**Algorithm.** `builtin_function_expand` accepts one or two arguments and calls `fe_walk` on the first. `fe_walk` copies the tree bottom-up. Wherever a child changed, it re-evaluates the rebuilt node with `eval_and_free`. Then, if the node has head `MeijerG`, it replaces the node with `meijerg_slater_expand(node, named = true)`. That function works as follows:

- `mg_pick` chooses the expansion. It uses z when p < q and 1/z when p > q. When p = q it uses the shorter expansion, or the one that converges at a numeric z, and it declines when m + n ≤ p.
- `mg_log_case` declines when two of the b's are an integer apart.
- Otherwise `mg_sum_expr` builds the sum of terms `C_h · z^(exponent) · pFq`. Each pFq is named where a classical form exists: `Exp`, a power, Bessel functions, `EllipticK`/`EllipticE`. Anything else stays `HypergeometricPFQ[...]` divided by the Gamma of its regularized lower parameters.

A node that does not expand comes back unchanged. The assumptions argument is accepted and ignored.

**Data structures.** The walk is a plain recursive copy of the `Expr` tree. It allocates a temporary child array per node and threads a `changed` flag upward. The expansion uses the `MgView`, `MgExp` and `MgTerm` structures from `meijer_g.c`, the same ones the automatic reduction in `MeijerG` uses.

**Complexity / limits.** The walk is linear in tree size, plus one evaluation per changed node. MeijerG is the only head with an expansion rule. `Gamma`, `PolyGamma`, Bessel functions at half-integer order, `StruveH`, `WhittakerM`/`WhittakerW` and `HypergeometricU` all pass through unchanged. So does the log case of `MeijerG`, and so does p = q with m + n ≤ p. A packed or `NDArray` buffer passes straight through.

**Attributes:** `Protected`.

## References

**See also:** [Beta](../../special-functions/Beta/), [Binomial](../../arithmetic/Binomial/), [Pochhammer](../../special-functions/Pochhammer/), [Factorial](../../arithmetic/Factorial/), [Gamma](../../special-functions/Gamma/), [BesselK](../../special-functions/BesselK/), [HypergeometricU](../../special-functions/HypergeometricU/), [HypergeometricPFQ](../../special-functions/HypergeometricPFQ/)

- L. J. Slater, *Generalized Hypergeometric Functions* (Cambridge University Press, 1966) — the Slater expansion of the G-function in pFq.
- Source: [`src/special_functions/functionexpand.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/functionexpand.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_hankel_spherical.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hankel_spherical.c)
- Tests: [`tests/test_hrep.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hrep.c)

## Notes & additional examples

### Notes

- Attribute: `Protected` only.
- So far there is one rule: each `MeijerG` subexpression is replaced by its Slater expansion (`meijerg_slater_expand`, with classical functions named where possible). The expansion is in z when p < q and in 1/z when p > q. When p = q it is in z unless m + n ≤ p; in that case the two expansions are not continuations of each other and the node is left alone. The tree is walked bottom-up and re-evaluated where it changed.
- A log-case `MeijerG` (two b's an integer apart) is returned unchanged, and so is every other head: `Gamma`, Bessel half-integer orders, `StruveH`, `WhittakerM` and so on.
- `FunctionExpand[expr, assum]` accepts assumptions but does not use them yet.
- Unlike Mathematica's `FunctionExpand`, it does not rewrite `Gamma`, `PolyGamma`, `Zeta` or the elementary special values.
- See also: `MeijerG`, `HypergeometricPFQ`, `Simplify`.
