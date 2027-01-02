# Product

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Product[f, {i, imax}]`**

gives the product of f for i from 1 to imax.

**`Product[f, {i, imin, imax}], Product[f, {i, imin, imax, di}] and Product[f, {i, {i1, i2, ...}}] use the standard iterator forms; multiple iterators give nested products (an inner bound may depend on an outer index). Product[f, i] gives the indefinite product (anti-quotient). The index is localised (HoldAll). Finite ranges are multiplied out directly; symbolic, indefinite and convergent infinite products are evaluated in exact closed form (n!, Pochhammer, Gamma ratios, base^k, QPochhammer, BarnesG) via a Method polyalgorithm.`**

<details>
<summary>Notes</summary>

Options: Method (Automatic | "Telescoping" | "Rational" | "Geometric" | "QProduct"), VerifyConvergence (default True; a divergent infinite product gives Product::div), GenerateConditions, Assumptions. N\[Product\[...\]\] routes to NProduct.

</details>

## Examples (35)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Product[k, {k, 1, n}]
Out[1]= Factorial[n]

In[2]:= Product[k + a, {k, 1, n}]
Out[2]= Pochhammer[1 + a, n]

In[3]:= Product[2^k, {k, 1, n}]
Out[3]= 2^(1/2 n (1 + n))

In[4]:= Product[1 + 1/k^2, {k, 1, Infinity}]
Out[4]= Sinh[Pi]/Pi

In[5]:= Product[1 - a q^k, {k, 0, n - 1}]
Out[5]= QPochhammer[a, q, n]

In[6]:= Product[k^k, {k, 1, n}]
Out[6]= Hyperfactorial[n]
```

### Scope (2)

```mathematica
In[7]:= Product[(k^2 - 1)/(k^2 + 1), {k, 2, Infinity}]
Out[7]= Pi Csch[Pi]

In[8]:= Product[(k^3 - 1)/(k^3 + 1), {k, 2, Infinity}]
Out[8]= 2/3
```

### Worked examples (10)

```mathematica
In[9]:= Product[1 - 1/k^2, {k, 2, n}]
Out[9]= (1 + n)/(2 n)

In[10]:= Product[k, {k, 1, n}]
Out[10]= Factorial[n]

In[11]:= Product[2^(k/2^k), {k, 1, Infinity}]
Out[11]= 4

In[12]:= Product[i^i, {i, 1, n}]
Out[12]= Hyperfactorial[n]

In[13]:= Product[Gamma[i], {i, 1, n-1}]
Out[13]= BarnesG[n]

In[14]:= Product[Sin[k Pi/n], {k, 1, n - 1}]
Out[14]= 2^(1 - n) n

In[15]:= Tan[k Pi/(2n+1)]
Out[15]= Tan[(k Pi)/(1 + 2 n)]

In[16]:= Tan[k Pi/(2n)]
Out[16]= Tan[(k Pi)/(2 n)]

In[17]:= Product[1 + c/k^2, {k, 1, Infinity}]
Out[17]= Sinh[Sqrt[c] Pi]/(Sqrt[c] Pi)

In[18]:= Product[1 + (1/3)^(2^k), {k, 0, Infinity}]
Out[18]= 3/2
```

### Applications (17)

A symbolic product in closed form

```mathematica
In[19]:= Product[k, {k, 1, n}]
Out[19]= Factorial[n]
```

A numeric range is multiplied out; the lower limit defaults to 1

```mathematica
In[20]:= Product[k^2, {k, 5}]
Out[20]= 14400
```

The index can run over a list

```mathematica
In[21]:= Product[2 k, {k, {1, 3, 5}}]
Out[21]= 120
```

Nested products

```mathematica
In[22]:= Product[i + j, {i, 1, 2}, {j, 1, i}]
Out[22]= 24
```

The indefinite product, starting from 1

```mathematica
In[23]:= Product[k, k]
Out[23]= Factorial[-1 + k]
```

An empty range gives 1

```mathematica
In[24]:= Product[k, {k, 1, 0}]
Out[24]= 1
```

Neighbouring factors cancel

```mathematica
In[25]:= Product[(k + 1)/(k + 2), {k, 1, n}, Method -> "Telescoping"]
Out[25]= 2/(2 + n)
```

Rising factorials of the complex roots

```mathematica
In[26]:= Product[k^2 + 1, {k, 1, n}, Method -> "Rational"]
Out[26]= Pochhammer[1 - I, n] Pochhammer[1 + I, n]
```

```mathematica
In[27]:= Product[a^k, {k, 1, n}, Method -> "Geometric"]
Out[27]= a^(1/2 n (1 + n))

In[28]:= Product[1 - q^k, {k, 1, n}, Method -> "QProduct"]
Out[28]= QPochhammer[q, q, n]
```

Euler's product for the sine

```mathematica
In[29]:= Product[1 - x^2/k^2, {k, 1, Infinity}]
Out[29]= Sin[Pi x]/(Pi x)
```

Over the primes: 1/Zeta[2]

```mathematica
In[30]:= Product[1 - 1/Prime[k]^2, {k, 1, Infinity}]
Out[30]= 6/Pi^2
```

Viete's product

```mathematica
In[31]:= Product[Cos[x/2^k], {k, 1, Infinity}]
Out[31]= Sin[x]/x
```

```mathematica
In[32]:= Product[1 - q^k, {k, 1, Infinity}, Assumptions -> 0 < q < 1]
Out[32]= QPochhammer[q, q]
```

A divergent product gives a message and is returned as it is

```mathematica
In[33]:= Product[1 + 1/k, {k, 1, Infinity}]
Out[33]= Product[1 + 1/k, {k, 1, Infinity}]
```

One that tends to zero has the value 0

```mathematica
In[34]:= Product[1 - 1/k, {k, 2, Infinity}]
Out[34]= 0
```

The logarithm of a product is the sum of the logarithms

```mathematica
In[35]:= Log[Product[1 + 1/k^2, {k, 1, 50}]] - Sum[Log[1 + 1/k^2], {k, 1, 50}] // N // Chop
Out[35]= 0
```

## Algorithm

product.c -- Product dispatcher for Mathilda.

```text
The multiplicative analogue of Sum (src/sum/sum.c).  Product is HoldAll: the
```

product variable and bounds must be held so that the iterator is not prematurely evaluated against an outer binding (exactly as Sum/Table/Do hold their iterator specs).

Responsibilities of this file (Stage 0):

```text
  - strip trailing options (Method -> "...", VerifyConvergence -> ..., etc.);
  - rewrite multiple iterators Product[f, s1, ..., sk] into nested single-spec
    products (outer-depends-on-inner bounds come for free);
  - finite explicit expansion: when a range resolves to a finite span of
    integers, or the spec iterates an explicit list, bind the variable and
    fold the evaluated terms with Times (an empty product is 1);
  - otherwise (symbolic bounds, Infinity, or the indefinite form Product[f,i])
    run a Method cascade over the context-qualified sub-algorithms
    Product`Telescoping, Product`Rational, Product`Geometric, Product`QProduct.
    Each sub-builtin returns the closed form (definite:
    Product`M[f,i,imin,imax]; indefinite: Product`M[f,i]) or comes back
    unevaluated to signal "fall through".  When all stages fall through the
    Product[...] is returned unevaluated (held).
```

Adding a later stage is purely additive: a new src/product/product_*.c file, one try_* line in the cascade, and one *_init() call in product_init().

Memory contract: builtin_product takes ownership of res but must not free it

```text
(the evaluator owns it).  Every Expr* allocated here is freed on all paths.
```

## Implementation notes

**Algorithm.** `builtin_product` reads the options, turns several iterators into nested one-iterator products, puts `Assumptions` into `$Assumptions`, and calls `product_one_spec`. A numeric range of up to 10^4 factors (`PRODUCT_ENUMERATE_MAX`) or a list is enumerated. An inexact body runs as one compiled machine loop. An infinite product is first classified as convergent, zero, divergent or undecided. The closed-form stages then run in order: Telescoping, Rational, Geometric, QProduct, Special, FiniteSpecial, Cantor, Viete, EulerPrime, RationalInfinite, BesselZero, Infinite, RationalInfiniteReal and LogSum. An indefinite product uses the first four, or is read as the product from 1 to `k - 1`. A `Method` runs one of the first four alone.

**Data structures.** An `IterSpec` holds the evaluated limits and step. The index is unbound with `iter_spec_shadow` while the body is examined. Exact factors are multiplied by binary splitting, which keeps the large integers balanced.

**Complexity / limits.** Enumeration is linear in the number of factors, with a cap of 10^8, or 10^12 in the compiled loop. A closed form costs the same for any range. With a symbolic limit and a step other than 1 the product stays unevaluated. The attributes are `HoldAll` and `Protected`. `GenerateConditions`, `GeneratedParameters` and `Regularization` are accepted but not read.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [Sum](../../calculus/Sum/), [Throw](../../control-flow/Throw/), [TimeConstrained](../../time-and-date/TimeConstrained/), [HoldAll](../../expression-information/HoldAll/), [NProduct](../../numerical-calculus/NProduct/), [List](../../lists-and-iteration/List/), [Automatic](../../expression-information/Automatic/), [True](../../control-flow/True/)

- Source: [`src/product/product.c`](https://github.com/stblake/mathilda/blob/main/src/product/product.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Assumptions` | `$Assumptions` | Conditions on the parameters, in force while the product is computed. |
| `GenerateConditions` | `False` | Accepted. It has no effect: no conditions are attached to an infinite product. |
| `GeneratedParameters` | `None` | Accepted. It has no effect: an indefinite product is returned without an arbitrary constant. |
| `Method` | `Automatic` | `Automatic` or the name of one algorithm, below. |
| `Regularization` | `None` | Accepted. It has no effect: a divergent product stays unevaluated. |
| `VerifyConvergence` | `True` | `False` skips the convergence test made before an infinite product is attempted. |

Values of `Method`. A named method runs alone: if it does not apply, the product stays unevaluated.

| Method | Algorithm and use |
|---|---|
| `Automatic` | Tries all the families in a fixed order, the cheapest first. |
| `"Telescoping"` | Rational factors whose numerator and denominator are shifts of each other. The answer is a rational function. |
| `"Rational"`, `"Hypergeometric"` | Factors the rational function into linear factors and returns `Pochhammer` or `Factorial` terms. |
| `"Geometric"`, `"PolynomialExponential"` | Factors of the form `c^p(k)`, by summing the exponent. |
| `"QProduct"` | Factors linear in `q^k`, as `QPochhammer`. |

### Notes

- `Product` has the attribute `HoldAll`. The index is local, and the limits are evaluated before the body.
- `Product[f, k]` is the product of `f` from 1 to `k - 1`, so its value at `k + 1` divided by its value at `k` is `f`.
- A numeric range of up to 10^4 factors is multiplied out. A longer one tries a closed form first.
- An infinite product that tends to `0` is given the value `0`. One that tends to infinity, or has no limit, gives `Product::div`.
- `N` of a product that stays unevaluated uses `NProduct`.
- See also `Sum`, `NProduct`, `Pochhammer`, `QPochhammer`, `Factorial`.
