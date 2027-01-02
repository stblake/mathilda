# O

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`O[x]^n`**

represents a term of order x^n, the truncation of a power series about x = 0.

**`O[x, x0]^n`**

represents a term of order (x - x0)^n.

**`O[x]`**

is SeriesData\[x, 0, {}, 1, 1, 1\]: added to an expression it makes a series (x + Sin\[x\] + O\[x\]^4).

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (13)

Expands the rest to the same order

```mathematica
In[1]:= Cos[x] + O[x]^5
Out[1]= 1 - 1/2 x^2 + 1/24 x^4 + O[x]^5
```

Higher terms are dropped

```mathematica
In[2]:= 1 + x + x^2 + x^3 + O[x]^3
Out[2]= 1 + x + x^2 + O[x]^3
```

Arithmetic keeps track of the order

```mathematica
In[3]:= (1 + x + O[x]^3)^2
Out[3]= 1 + 2 x + x^2 + O[x]^3
```

The result is as good as the worse factor

```mathematica
In[4]:= (1 + x + O[x]^3) (1 - x + O[x]^2)
Out[4]= 1 + O[x]^2
```

```mathematica
In[5]:= Exp[x + O[x]^4]
Out[5]= 1 + x + 1/2 x^2 + 1/6 x^3 + O[x]^4
```

About the point 1

```mathematica
In[6]:= Log[x] + O[x, 1]^3
Out[6]= (x - 1) - 1/2 (x - 1)^2 + O[x - 1]^3
```

Terms in 1/x, for large x

```mathematica
In[7]:= O[x, Infinity]^2
Out[7]= O[1/x]^2
```

```mathematica
In[8]:= x^2 O[x]^3
Out[8]= O[x]^5
```

One order is lost

```mathematica
In[9]:= D[Sin[x] + O[x]^5, x]
Out[9]= 1 - 1/2 x^2 + O[x]^4
```

One order is gained

```mathematica
In[10]:= Integrate[1 + x + O[x]^3, x]
Out[10]= x + 1/2 x^2 + O[x]^4
```

Drop the order term

```mathematica
In[11]:= Normal[Cos[x] + O[x]^5]
Out[11]= 1 - 1/2 x^2 + 1/24 x^4
```

```mathematica
In[12]:= FullForm[O[x]^3]
Out[12]= SeriesData[x, 0, List[], 3, 3, 1]
```

The limit at 0 can be read off

```mathematica
In[13]:= (Sin[x] - x + O[x]^6)/x^3
Out[13]= -1/6 + 1/120 x^2 + O[x]^3
```

## Implementation notes

**Algorithm.** `builtin_O` returns an empty series object:

- `O[x]` is `SeriesData[x, 0, {}, 1, 1, 1]`: no known terms, with the error term at order 1.
- `O[x, x0]` uses the expansion point `x0`. At `Infinity` the variable is `1/x`.

All other behaviour belongs to series arithmetic. `O[x]^n` is the power of a series and moves the error term to order `n`. In a sum, an ordinary term that is not a series is expanded with `Series` to the order of the error term and added. A product has the smaller of the orders that its factors allow. Functions of a series are evaluated by composing with their own expansion.

**Data structures.** A `SeriesData` expression holds the variable, the point, a list of coefficients, the first and last exponent, and a common denominator of the exponents, so fractional powers are possible.

**Complexity / limits.** `O` itself takes constant time. The cost of arithmetic is quadratic in the number of terms kept. The point `x0` must be free of the variable. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/calculus/series.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/series.c)
- Specification: [`docs/spec/builtins/power-series.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/power-series.md)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)

## Notes & additional examples

### Notes

`O[x]^n` stands for omitted terms of order `x^n` and higher. `O[x, x0]^n` stands for terms of order `(x - x0)^n`. Adding it to an expression turns the sum into a power series truncated at that order.

- The result is a `SeriesData` object. Arithmetic, powers, elementary functions, `D` and `Integrate` work on it and keep the right order.
- Replacing `x` by a number in a series object does not work, because the omitted terms have no value. Apply `Normal` first.
- At `x0 = Infinity` the expansion variable is `1/x`.
- See also: `Series`, `SeriesData`, `Normal`, `ComposeSeries`, `InverseSeries`.
