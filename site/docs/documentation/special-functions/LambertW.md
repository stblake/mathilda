# LambertW

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LambertW[z]`**

is ProductLog\[z\], the principal branch of the Lambert W function (the solution w of z == w E^w); LambertW\[k, z\] is the k-th branch ProductLog\[k, z\]. Evaluates to the ProductLog form.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Another name for ProductLog

```mathematica
In[1]:= LambertW[z]
Out[1]= ProductLog[z]
```

```mathematica
In[2]:= LambertW[1.]
Out[2]= 0.567143
```

The defining equation

```mathematica
In[3]:= w = LambertW[2.]; w Exp[w]
Out[3]= 2.0
```

Exact values

```mathematica
In[4]:= {LambertW[0], LambertW[E], LambertW[-1/E]}
Out[4]= {0, 1, -1}
```

The other real branch, for -1/E <= z < 0

```mathematica
In[5]:= LambertW[-1, -0.1]
Out[5]= -3.57715
```

A complex branch

```mathematica
In[6]:= LambertW[1, 1.]
Out[6]= -1.53391 + 4.37519*I
```

```mathematica
In[7]:= N[LambertW[1], 30]
Out[7]= 0.567143290409783872999968662210

In[8]:= LambertW[{0.5, 1., 2.}]
Out[8]= {0.351734, 0.567143, 0.852606}

In[9]:= D[LambertW[x], x]
Out[9]= ProductLog[x]/(x (1 + ProductLog[x]))

In[10]:= Series[LambertW[x], {x, 0, 5}]
Out[10]= x - x^2 + 3/2 x^3 - 8/3 x^4 + 125/24 x^5 + O[x]^6

In[11]:= Solve[x E^x == 3, x]
Out[11]= {{x -> ProductLog[3]}}
```

Share of a population that escapes an epidemic with reproduction number 2

```mathematica
In[12]:= -LambertW[-2. Exp[-2.]]/2
Out[12]= 0.203188
```

## Algorithm

Mathilda -- ProductLog, the Lambert W function.

```text
  ProductLog[z]     principal branch W_0(z): the solution w of z = w e^w.
  ProductLog[k, z]  the k-th branch W_k(z), k any integer (k == 0 principal).
```

Evaluation is layered so each kind of argument takes the cheapest accurate route:

```text
  exact special values   ->  ProductLog[0] = 0, ProductLog[E] = 1,
                             ProductLog[-1/E] = -1, ProductLog[-Pi/2] = I Pi/2,
                             ProductLog[+-Infinity/ComplexInfinity] = Infinity,
                             ProductLog[k, 0] = -Infinity  (k != 0)
  numeric (real/complex)  ->  unified complex-MPFR Halley core; the result is
                             a Real / MPFR leaf when it is real-valued for the
                             chosen branch, otherwise Complex[..]
  everything else        ->  stays symbolic (return NULL)
```

The numeric core (pl_core) builds on the shared `ncpx` complex-MPFR toolkit (numeric_complex.h). It seeds an initial approximation by region --

```text
  - branch-point series in p = sqrt(2(e z + 1)) near z = -1/e (branches 0,-1);
  - the Maclaurin seed z(1 - z + 3/2 z^2) for the principal branch near 0;
  - otherwise the asymptotic L1 - L2 + L2/L1 with L1 = log z + 2 pi i k,
    L2 = log L1
```

-- and refines it with Halley's cubically-convergent iteration

```text
  w <- w - (w e^w - z) / (e^w (w+1) - (w+2)(w e^w - z)/(2w+2))   (Corless 1996).
```

A real seed keeps the whole iteration exactly real (every ncpx op preserves a zero imaginary part), so real-valued branches return a real leaf with no imaginary noise. Working precision carries guard bits above the requested output precision.

```text
D[ProductLog[z], z] = ProductLog[z] / (z (1 + ProductLog[z]))  (calculus/deriv.c).
```

Series at 0, at the branch point -1/E, and at Infinity live in calculus/series.c.

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_lambertw` rewrites `LambertW[z]` to `ProductLog[z]` and `LambertW[k, z]` to `ProductLog[k, z]`. A call with another number of arguments stays as it is. All the work is done by `ProductLog`:

- Exact rules for values such as 0, `E` and `-1/E`.
- Machine numbers by compiled kernels (`sf_machine_productlog` and its complex form).
- Other numeric values by Halley's iteration on `w Exp[w] - z`. The starting point depends on the branch and the region: a series in `Sqrt[2 (E z + 1)]` near the branch point `-1/E`, and logarithms for large `|z|`. Arbitrary precision is the same iteration with more digits.

Derivatives, series, integration and the inverse relations used by `Solve` are also those of `ProductLog`, because the alias disappears on evaluation.

**Data structures.** None of its own; the rewrite copies the arguments into a new expression.

**Complexity / limits.** The rewrite is constant time. Since the evaluated form is `ProductLog`, a pattern that looks for `LambertW` in a result does not match. `Compile[]` has no machine code for this name, so use `ProductLog` inside a compiled function. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

- R. M. Corless, G. H. Gonnet, D. E. G. Hare, D. J. Jeffrey and D. E. Knuth, *On the Lambert W function*, Adv. Comput. Math. 5 (1996) 329-359.
- Source: [`src/special_functions/productlog.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/productlog.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_nsolve_bnp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nsolve_bnp.c)

## Notes & additional examples

### Notes

`LambertW[z]` is the principal solution `w` of `w Exp[w] == z`, and `LambertW[k, z]` is the solution on branch `k`. It is an alias: every call is rewritten to `ProductLog`, and results are printed with that name.

- The principal branch is real for `z >= -1/E`. Branch -1 is real for `-1/E <= z < 0`. All other branches are complex.
- The function inverts equations that mix a variable with its exponential or logarithm, such as `x^x == a` or `x + Exp[x] == a`.
- See also: `ProductLog`, `Solve`.
