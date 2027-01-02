### Worked examples

```mathematica
In[1]:= Sum[k^2, {k, 1, n}]  (* A symbolic upper limit gives a closed form *)
In[2]:= Sum[k, {k, 10}]  (* The lower limit defaults to 1 *)
In[3]:= Sum[i, {i, {2, 3, 7}}]  (* The index can run over an explicit list *)
In[4]:= Sum[x^k, {k, 0, 8, 2}]  (* A fourth entry is the step *)
```

```mathematica
In[1]:= Sum[f[i, j], {i, 1, 3}, {j, 1, i}]  (* Several iterators nest: the inner limit may use the outer index *)
```

```mathematica
In[1]:= Sum[k^2 2^k, k]  (* Without limits: the indefinite sum *)
In[2]:= Simplify[DifferenceDelta[Sum[k^2 2^k, k], k]]  (* Differencing gives the summand back *)
```

```mathematica
In[1]:= Sum[1/k^2, {k, 1, Infinity}]  (* Infinite series *)
In[2]:= Sum[(-1)^(k + 1)/k, {k, 1, Infinity}]  (* A conditionally convergent one *)
In[3]:= Sum[HarmonicNumber[k]/k^2, {k, 1, Infinity}]  (* An Euler sum *)
In[4]:= Sum[1/(k^2 + a^2), {k, -Infinity, Infinity}]  (* A sum over all the integers *)
```

```mathematica
In[1]:= Sum[Binomial[n, k]^2, {k, 0, n}]  (* A binomial identity *)
In[2]:= Sum[Binomial[n, k] x^k, {k, 0, n}]  (* The binomial theorem *)
```

```mathematica
In[1]:= Sum[x^k, {k, 0, Infinity}]  (* By default the convergence condition is not shown *)
In[2]:= Sum[x^k, {k, 0, Infinity}, GenerateConditions -> True]  (* Ask for it *)
In[3]:= Sum[1/k^s, {k, 1, Infinity}, Assumptions -> s > 2]  (* Assumptions settle the condition instead *)
```

```mathematica
In[1]:= Sum[1/(k (k + 1)), {k, 1, n}, Method -> "Gosper"]  (* Force one algorithm *)
In[2]:= Sum[Cos[k]/k^2, {k, 1, Infinity}, Method -> "Trigonometric"]
```

```mathematica
In[1]:= Sum[1/k, {k, 1, Infinity}]  (* A divergent series gives a message and stays as it is *)
In[2]:= N[Sum[1/(k^3 + k + 1), {k, 1, Infinity}]]  (* N of a sum is computed numerically *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Assumptions` | `$Assumptions` | Conditions on the parameters, in force while the sum is computed. They drop conditions they prove, and a series they make divergent is reported with `Sum::div`. |
| `GenerateConditions` | `False` | `True` wraps the answer of an infinite sum in a `ConditionalExpression` with the convergence condition on its parameters. Some families, such as `1/k^s`, carry their condition even at `False`. |
| `GeneratedParameters` | `None` | Accepted. It has no effect: an indefinite sum is returned without an arbitrary constant. |
| `Method` | `Automatic` | `Automatic` or the name of one algorithm, below. |
| `Regularization` | `None` | Accepted. It has no effect: a divergent series stays unevaluated whatever the value. |
| `VerifyConvergence` | `True` | `False` skips the convergence test and its `Sum::div` message. The result is then whatever a closed form gives, and may be meaningless for a divergent series. |

Values of `Method`. A named method runs alone: if it does not apply, the sum stays unevaluated.

| Method | Algorithm and use |
|---|---|
| `Automatic` | Tries the families below and several others in a fixed order and returns the first closed form. |
| `"Polynomial"` | Polynomial summands, finite or indefinite, through Faulhaber's formulas. |
| `"Geometric"`, `"PolynomialExponential"` | A polynomial times `c^k`. |
| `"Gosper"`, `"HypergeometricTermGosper"` | Gosper's algorithm. It decides whether a term with a rational term ratio has an antidifference of the same kind. |
| `"Rational"` | Rational summands, by partial fractions and `PolyGamma` or `Zeta` values. |
| `"Alternating"` | Infinite sums of `(-1)^k` times a rational function. |
| `"Euler"` | Infinite sums of harmonic numbers over powers of `k`. |
| `"Trigonometric"` | Infinite sums of sines and cosines over a power of `k`, through `PolyLog`. |
| `"Zeilberger"` | Creative telescoping: finds a recurrence in the upper limit `n` and solves it. For binomial sums. |

### Notes

- `Sum` has the attribute `HoldAll`. The index is local, and the limits are evaluated before the body.
- A numeric range of up to 10^6 terms is added term by term. A longer one tries a closed form first.
- A range with no terms gives `0`.
- A sum with a symbolic limit and a step other than 1, such as `{i, 1, n, 2}`, stays unevaluated.
- A summand with a pole on an infinite range, such as `1/k^2` from `k = 0`, gives `Sum::div`.
- An unknown option gives `Sum::optx`. An unknown method leaves the sum unevaluated without a message.
- See also `Product`, `NSum`, `SumConvergence`, `RSolve`, `DifferenceDelta`.
