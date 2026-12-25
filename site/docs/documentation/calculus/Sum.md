# Sum

!!! warning "Status: Partial"
    implemented with documented limitations or caveats; some argument forms fall through to symbolic/unevaluated output.

## Description

**`Sum[f, {i, imax}]`**

gives the sum of f for i from 1 to imax. Sum\[f, {i, imin, imax}\], Sum\[f, {i, imin, imax, di}\] and Sum\[f, {i, {i1, i2, ...}}\] use the standard iterator forms; multiple iterators give nested sums. Sum\[f, i\] gives the indefinite sum (antidifference). Symbolic and infinite sums are evaluated in closed form via Method -\> "Polynomial" | "Geometric" | "Gosper" | "Zeilberger" (creative telescoping with Hyper, for definite hypergeometric sums to a symbolic bound).

## Examples (50)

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

### Scope (39)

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

In[22]:= Sum[Binomial[n, k]/(k + 1), {k, 0, n}]
Out[22]= (-1 + 2^(1 + n))/(1 + n)

In[23]:= Sum[Binomial[n + k, k]/2^k, {k, 0, n}]
Out[23]= 2^n

In[24]:= Sum[1/(k + 3/7), {k, 12, 3000000}]
Out[24]= -PolyGamma[0, 87/7] + PolyGamma[0, 21000010/7]

In[25]:= Sum[1/k^3, {k, 1, 10^7}]
Out[25]= 1/2 (-PolyGamma[2, 1] + PolyGamma[2, 10000001])

In[26]:= Sum[1/(k^3 + k + 1), {k, 1, 10^7}]
Out[26]= -RootSum[1 + #1 + #1^3 &, (4/31 - 9/31 #1 + 6/31 #1^2) PolyGamma[0, 1 - #1] &] + RootSum[1 + #1 + #1^3 &, (4/31 - 9/31 #1 + 6/31 #1^2) PolyGamma[0, 10000001 - #1] &]

In[27]:= Sum[1/i^2, {i, 1, Infinity}]
Out[27]= 1/6 Pi^2

In[28]:= Sum[1/(i^2 (i^2 + 1)), {i, 1, Infinity}]
Out[28]= 1/6 (3 + Pi^2 - 3 Pi Coth[Pi])

In[29]:= Sum[1/(i (i^2 + 1)), {i, 1, Infinity}]
Out[29]= 1/2 (2 EulerGamma + PolyGamma[0, 1 - I] + PolyGamma[0, 1 + I])

In[30]:= Sum[(-1)^(k + 1)/k, {k, 1, Infinity}]
Out[30]= Log[2]

In[31]:= Sum[(-1)^k/(2 k + 1), {k, 1, Infinity}]
Out[31]= 1/4 (-4 + Pi)

In[32]:= Sum[(-1)^k/(2 k + 1)^2, {k, 0, Infinity}]
Out[32]= Catalan

In[33]:= Sum[HarmonicNumber[k]/k^2, {k, 1, Infinity}]
Out[33]= 2 Zeta[3]

In[34]:= Sum[HarmonicNumber[k, 2]/k^3, {k, 1, Infinity}]
Out[34]= 1/2 Pi^2 Zeta[3] - 9/2 Zeta[5]

In[35]:= Sum[HarmonicNumber[k]^2/k^2, {k, 1, Infinity}]
Out[35]= 17/360 Pi^4

In[36]:= Sum[Sin[k]/k, {k, 1, Infinity}]
Out[36]= 1/2 (-1 + Pi)

In[37]:= Sum[Cos[k]/k, {k, 1, Infinity}]
Out[37]= -Log[2] - Log[Sin[1/2]]

In[38]:= Sum[Sin[k]/k^2, {k, 1, Infinity}]
Out[38]= Im[PolyLog[2, E^I]]

In[39]:= Sum[(-1)^n Mod[n, 3]/n, {n, 1, Infinity}]
Out[39]= 1/9 (Sqrt[3] Pi - 9 Log[2])

In[40]:= Sum[JacobiSymbol[n, 5]/n, {n, 1, Infinity}]
Out[40]= (4 Log[2] - Log[32] + Log[3 + Sqrt[5]])/Sqrt[5]

In[41]:= Sum[Mod[n, 3]/(n (n + 1)), {n, 1, Infinity}]
Out[41]= Log[3]

In[42]:= Sum[(Mod[n, 3] - 1)/n^s, {n, 1, Infinity}]
Out[42]= ConditionalExpression[(-Zeta[s] + Zeta[s, 2/3])/3^s, Re[s] > 0]
```

### Options (1)

```mathematica
In[43]:= Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n}, Method -> "Zeilberger"]
Out[43]= (p + q)^n
```

### Applications (7)

```mathematica
In[44]:= Sum[k, {k, 1, 10}]
Out[44]= 55

In[45]:= Sum[k^2, {k, 1, n}]
Out[45]= 1/6 n (1 + n) (1 + 2 n)

In[46]:= Sum[k^5, {k, 1, n}]
Out[46]= 1/12 n^2 (1 + n)^2 (-1 + 2 n + 2 n^2)

In[47]:= Sum[r^k, {k, 0, n}]
Out[47]= -1/(-1 + r) + r^(1 + n)/(-1 + r)

In[48]:= Sum[k x^k, {k, 1, n}]
Out[48]= x/(1 - 2 x + x^2) + (x^(1 + n) (-1 - n - x + (1 + n) x))/(1 - 2 x + x^2)

In[49]:= Sum[1/2^k, {k, 0, Infinity}]
Out[49]= 2

In[50]:= Sum[x^k/k!, {k, 0, Infinity}]
Out[50]= E^x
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

**Algorithm.** `Sum` is `HoldAll` so the iterator variable and bounds are not
prematurely evaluated. The dispatcher `builtin_sum` (src/sum/sum.c) strips
trailing options, rewrites multiple iterators `Sum[f, s1, ..., sk]` into nested
single-spec sums (outer bounds may depend on inner variables), and then:

- **Finite explicit expansion** — when a range resolves to a finite integer
  span, or the spec iterates an explicit list, it binds the variable and folds
  the evaluated terms with `Plus` (runaway-guarded by `SUM_MAX_FINITE_TERMS`).
- **Closed-form cascade** — for symbolic bounds, `Infinity`, or the indefinite
  form `Sum[f, i]`, it runs the context-qualified sub-algorithms in order:
  `Sum\`Polynomial` (Faulhaber-style polynomial/telescoping sums,
  src/sum/sum_polynomial.c), `Sum\`Geometric` (geometric/exponential terms,
  src/sum/sum_geometric.c), then `Sum\`Gosper` (src/sum/sum_gosper.c). Each
  stage returns the closed form or comes back unevaluated to fall through; if
  all fall through, `Sum[...]` is returned held. A `Method -> "..."` option
  selects a single strict stage.

The key stage is **Gosper's algorithm** for indefinite hypergeometric
summation. Given a term `t(i)` whose ratio `r(i) = t(i+1)/t(i)` is rational
(`Simplify` reduces factorial ratios, `Together` yields polynomials `a, b`),
it computes the **Gosper–Petkovšek normal form** `r = (a/b)·(c(i+1)/c(i))` with
`gcd(a(i), b(i+h)) = 1` for all integers `h ≥ 0`, found via the dispersion set
(`GOSPER_DISPERSION_MAX`-capped) and GCD peeling. It then solves
`a(i)·x(i+1) − b(i−1)·x(i) = c(i)` for a polynomial `x` by undetermined
coefficients (`SolveAlways`); no solution proves `t` is not Gosper-summable.
The antidifference is `F(i) = (b(i−1)/c(i))·x(i)·t(i)`; the definite finite sum
is `F(imax+1) − F(imin)`. The output stays elementary (`R(i)·t(i)`).

**Data structures.** `Expr*` trees throughout; the Gosper stage builds on
Mathilda's polynomial builtins (`Expand`, `PolynomialGCD`, `PolynomialQuotient`,
degree queries) and `SolveAlways`.

**Complexity / limits.** Finite expansion is linear in the number of terms.
Gosper's procedure is a complete decision procedure for hypergeometric
antidifferences, but only for hypergeometric terms; non-hypergeometric or
non-summable inputs fall through to the held form. No creative-telescoping
(Zeilberger) for parametric/definite hypergeometric sums.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Integrate](../../calculus/Integrate/), [HoldAll](../../expression-information/HoldAll/), [Plus](../../arithmetic/Plus/), [Table](../../lists-and-iteration/Table/), [Pi](../../mathematical-constants/Pi/), [Product](../../calculus/Product/), [Compile](../../control-flow/Compile/), [Real](../../other-advanced/Real/)

- Petkovšek, Wilf & Zeilberger, "A=B" (A K Peters, 1996).
- Graham, Knuth & Patashnik, "Concrete Mathematics", 2nd ed. (Addison-Wesley, 1994), ch. 2 & 6.
- R. W. Gosper, "Decision procedure for indefinite hypergeometric summation", Proc. Natl. Acad. Sci. USA 75 (1978).
- M. Petkovšek, H. S. Wilf, D. Zeilberger, *A = B* (A K Peters, 1996).
- Source: [`src/sum/sum_gosper.c`](https://github.com/stblake/mathilda/blob/main/src/sum/sum_gosper.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_alg_curves_tuitman.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_tuitman.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)

## Notes & additional examples

### Notes

`Sum` evaluates numeric ranges directly and closes symbolic finite ranges in closed form through the polynomial, geometric, and Gosper (`Method`) routines — so `Sum[k^2, {k, 1, n}]` returns Faulhaber's polynomial and `Sum[k x^k, {k, 1, n}]` is summed by the Gosper backend over a symbolic upper bound. Some infinite sums are recognised: geometric series such as `Sum[1/2^k, {k, 0, Infinity}]` give `2`, and the exponential generating function `Sum[x^k/k!, {k, 0, Infinity}]` returns `E^x`. Zeta-type series such as `Sum[1/k^2, {k, 1, Infinity}]` are **not** evaluated and stay symbolic. `Sum` is `HoldAll`, so the iterator variable is not evaluated before the range is set up.
