# SumConvergence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SumConvergence[f, n]`**

gives the condition on the parameters of f for Sum\[f, {n, n0, Infinity}\] to converge: True, False, or a condition such as Re\[p\] \> 1 or Abs\[x\] \<= 1 && x != 1; the input is returned unevaluated when convergence cannot be decided. SumConvergence\[f, {n, a, Infinity}\] also requires every term from a on to be defined; {n, -Infinity, Infinity} covers both tails; SumConvergence\[f, {n1, n2, ...}\] treats the multiple sum (absolute convergence). Options: Assumptions, Direction -\> -1 (the sum to -Infinity), Method -\> Automatic | "RatioTest" | "RootTest" | "RaabeTest" | "IntegralTest".

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (16)

The condition on the parameter

```mathematica
In[1]:= SumConvergence[1/n^a, n]
Out[1]= Re[a] > 1
```

The harmonic series diverges

```mathematica
In[2]:= SumConvergence[1/n, n]
Out[2]= False
```

The boundary of the disk of convergence is included where it belongs

```mathematica
In[3]:= SumConvergence[x^n/n, n]
Out[3]= Abs[x] <= 1 && x != 1
```

A radius of convergence

```mathematica
In[4]:= SumConvergence[n!/n^n x^n, n]
Out[4]= Abs[x] < E
```

With limits, every term must also be defined

```mathematica
In[5]:= SumConvergence[1/(n - a)^2, {n, 5, Infinity}]
Out[5]= NotElement[a, Integers] || a < 5
```

A double series

```mathematica
In[6]:= SumConvergence[1/(n + m)^p, {n, m}]
Out[6]= Re[p] > 2
```

Both tails must converge

```mathematica
In[7]:= SumConvergence[2^n, {n, -Infinity, Infinity}]
Out[7]= False
```

The tail towards -Infinity only

```mathematica
In[8]:= SumConvergence[2^n, n, Direction -> -1]
Out[8]= True
```

Alternating series

```mathematica
In[9]:= SumConvergence[(-1)^n/n^p, n, Assumptions -> p > 0]
Out[9]= True
```

For real x: an interval

```mathematica
In[10]:= SumConvergence[x^n/(n 3^n), n, Assumptions -> Element[x, Reals]]
Out[10]= -3 <= x < 3
```

Gauss's test settles the harmonic series

```mathematica
In[11]:= SumConvergence[1/n, n, Method -> "GaussTest"]
Out[11]= False
```

The ratio test says nothing here, so the input is returned

```mathematica
In[12]:= SumConvergence[1/n, n, Method -> "RatioTest"]
Out[12]= SumConvergence[1/n, n, Method -> "RatioTest"]
```

Cauchy condensation

```mathematica
In[13]:= SumConvergence[1/(n Log[n]^2), n, Method -> "CondensationTest"]
Out[13]= True
```

```mathematica
In[14]:= SumConvergence[Sin[n]/n, n, Method -> "DirichletTest"]
Out[14]= True
```

A test with its own setting

```mathematica
In[15]:= SumConvergence[1/n^2, n, Method -> {"KummerTest", "Sequence" -> n}]
Out[15]= True
```

An open problem, the Flint Hills series, stays undecided

```mathematica
In[16]:= SumConvergence[1/(n^3 Sin[n]^2), n]
Out[16]= SumConvergence[Csc[n]^2/n^3, n]
```

## Algorithm

sum_convergence.c -- SumConvergence[f, n] and its forms.

```text
  SumConvergence[f, n]                     the tail, generic parameters
  SumConvergence[f, {n}]                   the same
  SumConvergence[f, {n, a, Infinity}]      the tail, and every term defined
  SumConvergence[f, {n, -Infinity, Infinity}]  both tails, every term defined
  SumConvergence[f, {n1, n2, ...}]         a multiple sum (absolute convergence)
  SumConvergence[f, {n, a, oo}, ..., {m, b, oo}]
```

Options: Assumptions :> $Assumptions, Direction -> 1 (-1: the sum to -Infinity), Method -> Automatic | "RatioTest" | "RootTest" | "RaabeTest" | "IntegralTest".

The answer is True, False, a condition on the parameters, or the input unevaluated when convergence is not decided (never False for "unknown").

```text
The engine is sum_conv_condition (sum_conv_cond.c).  A named Method decides
```

with that test where it is conclusive; the parameter values where it is inconclusive (its statistic equal to 1) are completed by the full engine, so the answer stays exact, and the input stays unevaluated when the test is conclusive nowhere (1/n with the ratio test).

Multiple sums are read as absolutely (unconditionally) convergent sums: a separable term (a product of one-variable factors) gives the conjunction of the one-variable conditions; a coupled term c Q^-s with Q a polynomial of positive coefficients that is homogeneous, or a sum of pure powers c_i n_i^(a_i), is decided by the integral criterion (Sum over N^d of Q^-s converges iff Re[s] > Sum_i 1/a_i; homogeneous of

```text
degree q: Re[s] q > d).  Other coupled terms stay unevaluated.
```

## Implementation notes

**Algorithm.** The builtin reads the iterator form and the options, then asks `sum_conv_condition` (`src/sum/sum_conv_cond.c`) for the condition of each tail. The term is first written on an asymptotic scale, a constant times powers of `E^n`, `n^n`, `n`, `Log[n]` and `Log[Log[n]]` with exact coefficients that may contain parameters. A hypergeometric reader takes them from the exact term ratio, and a growth reader takes them from the structure of the term, with Stirling's formula for factorials. The condition is then built level by level: the first level off its threshold decides, and a unimodular ratio other than 1 uses Dirichlet's test. Named tests are in `src/sum/sum_conv_methods.c`. Their inconclusive region is completed by the same engine (`regions_decide`).

**Data structures.** A scale record of `Expr*` coefficients, one for each level. A condition is an ordinary `And`/`Or` expression, simplified by `sum_conv_canonical`.

**Complexity / limits.** The cost is a few `Limit` and `Refine` calls per term. Multiple series must be separable or homogeneous. Undecided phases give the unevaluated input. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/), [Factorial](../../arithmetic/Factorial/), [Gamma](../../special-functions/Gamma/), [Pochhammer](../../special-functions/Pochhammer/), [Binomial](../../arithmetic/Binomial/), [HarmonicNumber](../../special-functions/HarmonicNumber/)

- K. Knopp, *Theory and Application of Infinite Series* (Blackie, 1951).
- Source: [`src/sum/sum_convergence.c`](https://github.com/stblake/mathilda/blob/main/src/sum/sum_convergence.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_sum_convergence.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sum_convergence.c)
- Tests: [`tests/test_sum_convergence_methods.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sum_convergence_methods.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Assumptions` | `$Assumptions` | Conditions on the parameters. The answer is the condition that remains once they hold. Contradictory assumptions leave the input unevaluated. |
| `Direction` | `1` | `1` sums towards `Infinity`, `-1` towards `-Infinity`. |
| `Method` | `Automatic` | `Automatic` or a named test, below. Settings go in a list: `{"name", "setting" -> value}`. |

Values of `Method`. Write `a` for the term and `q` for `a[n]/a[n + 1]`. `Automatic` reads the growth of the term and applies all the criteria it needs. A named test decides where it is conclusive, and the general engine fills in the parameter values where it is not. The input stays unevaluated if the test does not apply or is conclusive nowhere.

| Method | Test |
|---|---|
| `"RatioTest"` | The limit of `Abs[a[n + 1]/a[n]]` against 1. For factorials and powers. |
| `"RootTest"` | The limit of `Abs[a]^(1/n)` against 1. |
| `"RaabeTest"` | The limit of `n (q - 1)` against 1. For positive terms with ratio 1. |
| `"GaussTest"` | Writes `q` as `1 + h/n + ...`: convergent exactly for `h > 1`. Also decides `h = 1`. |
| `"BertrandTest"` | Refines Raabe's test by `Log[n]` factors. `"Depth"` (1 to 4, default 1) is the number of refinements. |
| `"KummerTest"` | The sign of the limit of `b[n] q - b[n + 1]`. `"Sequence"` is `b`, default `n`. |
| `"CondensationTest"` | Replaces a decreasing positive term by `(u[n + 1] - u[n]) a[u[n]]`. `"Sequence"` is `u`, default `2^n`. |
| `"ErmakoffTest"` | The limit of `E^n a[E^n]/a[n]` against 1. For logarithmic terms. |
| `"IntegralTest"` | Compares a positive monotone term with its integral. |
| `"DirichletTest"`, `"DedekindTest"` | An oscillating factor with bounded partial sums times an amplitude that tends to 0. Proves convergence only. |
| `"AbelTest"` | A convergent series times a monotone bounded factor. Proves convergence only. |
| `"EulerMaclaurinTest"` | The sum and the integral converge together if the derivative is absolutely integrable. For slow oscillations. |
| `"VanDerCorputTest"` | Bounds for exponential sums with a smooth phase, such as `E^(I n^(1/2))`. |

### Notes

- The result is `True`, `False`, a condition on the parameters, or the unevaluated input. An unevaluated result means undecided. It never means divergent.
- `SumConvergence[f, n]` asks only about the tail, so the first index does not matter. Give `{n, a, Infinity}` to have every term from `a` on checked too.
- A multiple series is tested for absolute convergence.
- See also `Sum`, `NSum`, `Limit`.
