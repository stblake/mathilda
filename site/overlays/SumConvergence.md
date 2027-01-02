### Worked examples

```mathematica
In[1]:= SumConvergence[1/n^a, n]  (* The condition on the parameter *)
In[2]:= SumConvergence[1/n, n]  (* The harmonic series diverges *)
In[3]:= SumConvergence[x^n/n, n]  (* The boundary of the disk of convergence is included where it belongs *)
In[4]:= SumConvergence[n!/n^n x^n, n]  (* A radius of convergence *)
```

```mathematica
In[1]:= SumConvergence[1/(n - a)^2, {n, 5, Infinity}]  (* With limits, every term must also be defined *)
In[2]:= SumConvergence[1/(n + m)^p, {n, m}]  (* A double series *)
In[3]:= SumConvergence[2^n, {n, -Infinity, Infinity}]  (* Both tails must converge *)
In[4]:= SumConvergence[2^n, n, Direction -> -1]  (* The tail towards -Infinity only *)
```

```mathematica
In[1]:= SumConvergence[(-1)^n/n^p, n, Assumptions -> p > 0]  (* Alternating series *)
In[2]:= SumConvergence[x^n/(n 3^n), n, Assumptions -> Element[x, Reals]]  (* For real x: an interval *)
```

```mathematica
In[1]:= SumConvergence[1/n, n, Method -> "GaussTest"]  (* Gauss's test settles the harmonic series *)
In[2]:= SumConvergence[1/n, n, Method -> "RatioTest"]  (* The ratio test says nothing here, so the input is returned *)
In[3]:= SumConvergence[1/(n Log[n]^2), n, Method -> "CondensationTest"]  (* Cauchy condensation *)
In[4]:= SumConvergence[Sin[n]/n, n, Method -> "DirichletTest"]
In[5]:= SumConvergence[1/n^2, n, Method -> {"KummerTest", "Sequence" -> n}]  (* A test with its own setting *)
```

```mathematica
In[1]:= SumConvergence[1/(n^3 Sin[n]^2), n]  (* An open problem, the Flint Hills series, stays undecided *)
```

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
