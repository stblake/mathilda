# Sum

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Sum[f, {i, imax}]`**

gives the sum of f for i from 1 to imax. Sum\[f, {i, imin, imax}\], Sum\[f, {i, imin, imax, di}\] and Sum\[f, {i, {i1, i2, ...}}\] use the standard iterator forms; multiple iterators give nested sums. Sum\[f, i\] gives the indefinite sum (antidifference). Symbolic and infinite sums are evaluated in closed form via Method -\> "Polynomial" | "Geometric" | "Gosper" | "Zeilberger" (creative telescoping with Hyper, for definite hypergeometric sums to a symbolic bound).

## Examples (66)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Sum[i^2, {i, 1, 100}]
Out[1]= 338350

In[2]:= Sum[i^2, {i, 1, n}]
Out[2]= 1/6 n (1 + n) (1 + 2 n)

In[3]:= Sum[f[i, j], {i, 1, 3}, {j, 1, i}]
Out[3]= f[1, 1] + f[2, 1] + f[2, 2] + f[3, 1] + f[3, 2] + f[3, 3]
```

### Scope (42)

```mathematica
In[4]:= Sum[i^3, {i, 1, n}]
Out[4]= 1/4 n^2 (1 + n)^2

In[5]:= Sum[i^2, i]
Out[5]= 1/6 (-1 + i) i (-1 + 2 i)

In[6]:= Sum[a^i, i]
Out[6]= a^i/(-1 + a)

In[7]:= Sum[q1^i q2^i, i]
Out[7]= (q1 q2)^i/(-1 + q1 q2)

In[8]:= Sum[k^2/2^k, {k, 0, Infinity}]
Out[8]= 6

In[9]:= Sum[k^3/2^k, {k, 0, Infinity}]
Out[9]= 26

In[10]:= Sum[k k!, k]
Out[10]= Factorial[k]

In[11]:= Sum[k k!, {k, 1, n}]
Out[11]= -1 + Factorial[1 + n]

In[12]:= Sum[1/(i (i + 1)), {i, 1, n}]
Out[12]= 1 - 1/(1 + n)

In[13]:= Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}]
Out[13]= (p + q)^n

In[14]:= Sum[Binomial[n, k] p^k q^(n - k), {k, 1, n}]
Out[14]= -q^n + (p + q)^n

In[15]:= Sum[k Binomial[n, k] p^k (1 - p)^(n - k), {k, 0, n}]
Out[15]= n p

In[16]:= Sum[Binomial[m, k] Binomial[n, r - k], {k, 0, r}]
Out[16]= Binomial[m + n, r]

In[17]:= Sum[z^k/k!, {k, 0, Infinity}]
Out[17]= E^z

In[18]:= Sum[x^k, {k, 0, Infinity}]
Out[18]= 1/(1 - x)

In[19]:= Sum[z^k/(2 k)!, {k, 0, Infinity}]
Out[19]= Cosh[Sqrt[z]]

In[20]:= Sum[2^k/Binomial[2 k, k], {k, 1, Infinity}]
Out[20]= 1 + 1/2 Pi

In[21]:= Sum[1/Binomial[2 k, k], {k, 0, Infinity}]
Out[21]= 4/3 + (2 Pi)/(9 Sqrt[3])

In[22]:= Sum[1/n!, {n, 0, k}]
Out[22]= (E Gamma[1 + k, 1])/Factorial[k]

In[23]:= Sum[(-1)^n/(2 n + 1), {n, 0, k}]
Out[23]= 1/4 (Pi + (-1)^k (-PolyGamma[0, 1/4 (3 + 2 k)] + PolyGamma[0, 1/4 (5 + 2 k)]))

In[24]:= Sum[1/n!^2, {n, 0, k}]
Out[24]= BesselI[0, 2] - HypergeometricPFQ[{1}, {2 + k, 2 + k}, 1]/Factorial[1 + k]^2

In[25]:= Sum[Binomial[n, k]/(k + 1), {k, 0, n}]
Out[25]= (-1 + 2^(1 + n))/(1 + n)

In[26]:= Sum[Binomial[n + k, k]/2^k, {k, 0, n}]
Out[26]= 2^n

In[27]:= Sum[1/(k + 3/7), {k, 12, 3000000}]
Out[27]= -PolyGamma[0, 87/7] + PolyGamma[0, 21000010/7]

In[28]:= Sum[1/k^3, {k, 1, 10^7}]
Out[28]= 1/2 (-PolyGamma[2, 1] + PolyGamma[2, 10000001])

In[29]:= Sum[1/(k^3 + k + 1), {k, 1, 10^7}]
Out[29]= -RootSum[1 + #1 + #1^3 &, (4/31 - 9/31 #1 + 6/31 #1^2) PolyGamma[0, 1 - #1] &] + RootSum[1 + #1 + #1^3 &, (4/31 - 9/31 #1 + 6/31 #1^2) PolyGamma[0, 10000001 - #1] &]

In[30]:= Sum[1/i^2, {i, 1, Infinity}]
Out[30]= 1/6 Pi^2

In[31]:= Sum[1/(i^2 (i^2 + 1)), {i, 1, Infinity}]
Out[31]= 1/6 (3 + Pi^2 - 3 Pi Coth[Pi])

In[32]:= Sum[1/(i (i^2 + 1)), {i, 1, Infinity}]
Out[32]= 1/2 (2 EulerGamma + PolyGamma[0, 1 - I] + PolyGamma[0, 1 + I])

In[33]:= Sum[(-1)^(k + 1)/k, {k, 1, Infinity}]
Out[33]= Log[2]

In[34]:= Sum[(-1)^k/(2 k + 1), {k, 1, Infinity}]
Out[34]= 1/4 (-4 + Pi)

In[35]:= Sum[(-1)^k/(2 k + 1)^2, {k, 0, Infinity}]
Out[35]= Catalan

In[36]:= Sum[HarmonicNumber[k]/k^2, {k, 1, Infinity}]
Out[36]= 2 Zeta[3]

In[37]:= Sum[HarmonicNumber[k, 2]/k^3, {k, 1, Infinity}]
Out[37]= 1/2 Pi^2 Zeta[3] - 9/2 Zeta[5]

In[38]:= Sum[HarmonicNumber[k]^2/k^2, {k, 1, Infinity}]
Out[38]= 17/360 Pi^4

In[39]:= Sum[Sin[k]/k, {k, 1, Infinity}]
Out[39]= 1/2 (-1 + Pi)

In[40]:= Sum[Cos[k]/k, {k, 1, Infinity}]
Out[40]= -Log[2] - Log[Sin[1/2]]

In[41]:= Sum[Sin[k]/k^2, {k, 1, Infinity}]
Out[41]= Im[PolyLog[2, E^I]]

In[42]:= Sum[(-1)^n Mod[n, 3]/n, {n, 1, Infinity}]
Out[42]= 1/9 (Sqrt[3] Pi - 9 Log[2])

In[43]:= Sum[JacobiSymbol[n, 5]/n, {n, 1, Infinity}]
Out[43]= (4 Log[2] - Log[32] + Log[3 + Sqrt[5]])/Sqrt[5]

In[44]:= Sum[Mod[n, 3]/(n (n + 1)), {n, 1, Infinity}]
Out[44]= Log[3]

In[45]:= Sum[(Mod[n, 3] - 1)/n^s, {n, 1, Infinity}]
Out[45]= ConditionalExpression[(-Zeta[s] + Zeta[s, 2/3])/3^s, Re[s] > 0]
```

### Options (1)

```mathematica
In[46]:= Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}, Method -> "Zeilberger"]
Out[46]= (p + q)^n
```

### Applications (20)

A symbolic upper limit gives a closed form

```mathematica
In[47]:= Sum[k^2, {k, 1, n}]
Out[47]= 1/6 n (1 + n) (1 + 2 n)
```

The lower limit defaults to 1

```mathematica
In[48]:= Sum[k, {k, 10}]
Out[48]= 55
```

The index can run over an explicit list

```mathematica
In[49]:= Sum[i, {i, {2, 3, 7}}]
Out[49]= 12
```

A fourth entry is the step

```mathematica
In[50]:= Sum[x^k, {k, 0, 8, 2}]
Out[50]= 1 + x^2 + x^4 + x^6 + x^8
```

Several iterators nest: the inner limit may use the outer index

```mathematica
In[51]:= Sum[f[i, j], {i, 1, 3}, {j, 1, i}]
Out[51]= f[1, 1] + f[2, 1] + f[2, 2] + f[3, 1] + f[3, 2] + f[3, 3]
```

Without limits: the indefinite sum

```mathematica
In[52]:= Sum[k^2 2^k, k]
Out[52]= 2^k (6 - 4 k + k^2)
```

Differencing gives the summand back

```mathematica
In[53]:= Simplify[DifferenceDelta[Sum[k^2 2^k, k], k]]
Out[53]= 2^k k^2
```

Infinite series

```mathematica
In[54]:= Sum[1/k^2, {k, 1, Infinity}]
Out[54]= 1/6 Pi^2
```

A conditionally convergent one

```mathematica
In[55]:= Sum[(-1)^(k + 1)/k, {k, 1, Infinity}]
Out[55]= Log[2]
```

An Euler sum

```mathematica
In[56]:= Sum[HarmonicNumber[k]/k^2, {k, 1, Infinity}]
Out[56]= 2 Zeta[3]
```

A sum over all the integers

```mathematica
In[57]:= Sum[1/(k^2 + a^2), {k, -Infinity, Infinity}]
Out[57]= (Pi Coth[a Pi])/a
```

A binomial identity

```mathematica
In[58]:= Sum[Binomial[n, k]^2, {k, 0, n}]
Out[58]= Binomial[2 n, n]
```

The binomial theorem

```mathematica
In[59]:= Sum[Binomial[n, k] x^k, {k, 0, n}]
Out[59]= (1 + x)^n
```

By default the convergence condition is not shown

```mathematica
In[60]:= Sum[x^k, {k, 0, Infinity}]
Out[60]= 1/(1 - x)
```

Ask for it

```mathematica
In[61]:= Sum[x^k, {k, 0, Infinity}, GenerateConditions -> True]
Out[61]= ConditionalExpression[1/(1 - x), Abs[x] < 1]
```

Assumptions settle the condition instead

```mathematica
In[62]:= Sum[1/k^s, {k, 1, Infinity}, Assumptions -> s > 2]
Out[62]= Zeta[s]
```

Force one algorithm

```mathematica
In[63]:= Sum[1/(k (k + 1)), {k, 1, n}, Method -> "Gosper"]
Out[63]= 1 - 1/(1 + n)
```

```mathematica
In[64]:= Sum[Cos[k]/k^2, {k, 1, Infinity}, Method -> "Trigonometric"]
Out[64]= Re[PolyLog[2, E^I]]
```

A divergent series gives a message and stays as it is

```mathematica
In[65]:= Sum[1/k, {k, 1, Infinity}]
Out[65]= Sum[1/k, {k, 1, Infinity}]
```

N of a sum is computed numerically

```mathematica
In[66]:= N[Sum[1/(k^3 + k + 1), {k, 1, Infinity}]]
Out[66]= 0.494725
```

## Algorithm

sum.c -- Sum dispatcher for Mathilda.

Sum is HoldAll: the summation variable and bounds must be held so that the iterator is not prematurely evaluated against an outer binding (exactly as Table/Do hold their iterator specs).

Responsibilities of this file (Stage 0):

```text
  - strip trailing options (Method -> "...", etc.);
  - rewrite multiple iterators Sum[f, s1, ..., sk] into nested single-spec
    sums (outer-depends-on-inner bounds come for free);
  - finite explicit expansion: when a range resolves to a finite span of
    integers, or the spec iterates an explicit list, bind the variable and
    fold the evaluated terms with Plus;
  - otherwise (symbolic bounds, Infinity, or the indefinite form Sum[f,i])
    run a Method cascade over the context-qualified sub-algorithms
    Sum`Polynomial, Sum`Geometric, Sum`Gosper.  Each sub-builtin returns the
    closed form (definite: Sum`M[f,i,imin,imax]; indefinite: Sum`M[f,i]) or
    comes back unevaluated to signal "fall through".  When all stages fall
    through the Sum[...] is returned unevaluated (held).
```

Adding a later stage is purely additive: a new src/sum/sum_*.c file, one try_* line in the cascade, and one *_init() call in sum_init().

Memory contract: builtin_sum takes ownership of res but must not free it

```text
(the evaluator owns it).  Every Expr* allocated here is freed on all paths.
```

## Implementation notes

**Algorithm.** `builtin_sum` reads the options, turns several iterators into nested one-iterator sums, puts `Assumptions` into `$Assumptions` for the evaluation, and calls `sum_one_spec`. A numeric range of up to 10^6 terms (`SUM_ENUMERATE_MAX`) is enumerated. An inexact body runs as one compiled machine loop. Otherwise the series is first tested for poles and convergence, and then `dispatch_def_stages` tries in order: Hurwitz, Polynomial, Geometric, Gosper, Alternating, Trigonometric, Periodic, Dirichlet, ZetaSeries, Rational, LogZeta, LogRational, Euler, EulerNonlinear, Hypergeometric, Zeilberger (finite symbolic upper limit), Lambert and Tail. An indefinite sum tries Polynomial, Geometric and Gosper only. A `Method` runs one of these alone. Each is also callable as a function in the ``Sum` `` context.

**Data structures.** An `IterSpec` holds the evaluated limits and step. The index is unbound with `iter_spec_shadow` while the body is examined. Exact terms are collected in an array and added as a balanced tree.

**Complexity / limits.** Enumeration is linear in the number of terms, with a cap of 10^8 terms, or 10^12 in the compiled loop. A closed form costs the same for any range. The attributes are `HoldAll` and `Protected`. `GeneratedParameters` and `Regularization` are accepted but not read.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Throw](../../control-flow/Throw/), [TimeConstrained](../../time-and-date/TimeConstrained/), [Product](../../calculus/Product/), [NSum](../../numerical-calculus/NSum/), [Coth](../../elementary-functions/Coth/), [Assumptions](../../expression-information/Assumptions/), [Binomial](../../arithmetic/Binomial/), [Gamma](../../special-functions/Gamma/)

- M. Petkovsek, H. S. Wilf, D. Zeilberger, *A = B* (A K Peters, 1996).
- R. W. Gosper, Decision procedure for indefinite hypergeometric summation, Proc. Natl. Acad. Sci. USA 75 (1978).
- R. L. Graham, D. E. Knuth, O. Patashnik, *Concrete Mathematics*, 2nd ed. (Addison-Wesley, 1994).
- Source: [`src/sum/sum.c`](https://github.com/stblake/mathilda/blob/main/src/sum/sum.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_alg_curves_tuitman.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_tuitman.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)

## Notes & additional examples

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
