# Convergents

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Convergents[{a0, a1, ..., an}]`**

gives the convergents p\_k/q\_k of the continued fraction with those terms, from p\_k = a\_k p\_(k-1) + p\_(k-2) and q\_k = a\_k q\_(k-1) + q\_(k-2) with numerator and denominator expanded; the terms may be symbolic.

**`Convergents[x]`**

gives the convergents of ContinuedFraction\[x\] for a rational or inexact x.

**`Convergents[x, n]`**

gives the first n (of the first n terms of a list).

<details>
<summary>Notes</summary>

A periodic expansion has no finite list and stays unevaluated.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The partial values of 1 + 1/(2 + 1/(2 + ...))

```mathematica
In[1]:= Convergents[{1, 2, 2, 2, 2}]
Out[1]= {1, 3/2, 7/5, 17/12, 41/29}
```

A rational number ends with itself

```mathematica
In[2]:= Convergents[47/17]
Out[2]= {2, 3, 11/4, 47/17}
```

The terms behind the previous result

```mathematica
In[3]:= ContinuedFraction[47/17]
Out[3]= {2, 1, 3, 4}
```

The first five convergents, among them 22/7 and 355/113

```mathematica
In[4]:= Convergents[Pi, 5]
Out[4]= {3, 22/7, 333/106, 355/113, 103993/33102}
```

Ratios of Fibonacci numbers

```mathematica
In[5]:= Convergents[GoldenRatio, 8]
Out[5]= {1, 2, 3/2, 5/3, 8/5, 13/8, 21/13, 34/21}
```

An approximate number uses the terms its precision supports

```mathematica
In[6]:= Convergents[2.75]
Out[6]= {2, 3, 11/4}
```

Symbolic terms work too

```mathematica
In[7]:= Convergents[{a, b, c}]
Out[7]= {a, (1 + a b)/b, (a + c + a b c)/(1 + b c)}
```

Only the first two

```mathematica
In[8]:= Convergents[{1, 2, 3, 4}, 2]
Out[8]= {1, 3/2}
```

```mathematica
In[9]:= Last[Convergents[{3, 7, 15, 1}]] == FromContinuedFraction[{3, 7, 15, 1}]
Out[9]= True
```

The errors alternate in sign and shrink

```mathematica
In[10]:= N[Convergents[Sqrt[2], 6] - Sqrt[2]]
Out[10]= {-0.414214, 0.0857864, -0.0142136, 0.0024531, -0.000420459, 0.0000721519}
```

Solutions of the Pell equation x^2 - 7 y^2 = 1

```mathematica
In[11]:= Select[Convergents[Sqrt[7], 12], Numerator[#]^2 - 7 Denominator[#]^2 == 1 &]
Out[11]= {8/3, 127/48, 2024/765}
```

## Implementation notes

**Algorithm.** `builtin_convergents` gets the list of terms first: the argument itself if it is a list, otherwise the value of `ContinuedFraction[x]` or `ContinuedFraction[x, n]`. With a list and a count it uses `Take`. Then it runs the recurrences `p_k = a_k p_(k-1) + p_(k-2)` and `q_k = a_k q_(k-1) + q_(k-2)`, starting from `1, 0` and `0, 1`, and returns every `p_k/q_k`.

There are two versions of the loop. `conv_integer` is used when every term is an integer and works in GMP integers. Consecutive convergents satisfy `p_k q_(k-1) - p_(k-1) q_k = ±1`, so `p_k` and `q_k` have no common factor and the fraction is built without a gcd. `conv_generic` handles rational, real and symbolic terms through the evaluator, and expands the numerator and denominator at each step. It also takes over when an integer denominator is zero.

**Data structures.** Two numerators and two denominators are kept; the results go into an array of expressions. `conv_terms` turns a packed list of terms into an ordinary one.

**Complexity / limits.** `n` steps, with integers that grow linearly in length. A list that contains a sublist, which is how a periodic expansion is written, has no finite list of convergents, and the call stays unevaluated. Attribute: `Protected`.

- `Protected`. A wrong argument count draws `Convergents::argt`.
- From the recurrences p_k = a_k p_(k-1) + p_(k-2) and q_k = a_k q_(k-1) + q_(k-2),
  with (p_(-1), q_(-1)) = (1, 0) and (p_(-2), q_(-2)) = (0, 1).
- Integer terms run in GMP. Since p_k q_(k-1) − p_(k-1) q_k = ±1, each p_k/q_k is
  already in lowest terms and no gcd is taken: the 629 convergents of a 1024-bit
  rational (Wiener's attack) take 2.6 ms.
- Other terms (rationals, symbols) run the same recurrences in the evaluator, with
  numerator and denominator expanded: `Convergents[{a, b, c}]` is
  `{a, (1 + a b)/b, (a + c + a b c)/(1 + b c)}`.
- A zero denominator gives `ComplexInfinity`, with `Power::infy`.
- A periodic expansion (`Convergents[Sqrt[2]]`) has no finite list and stays
  unevaluated. `Convergents[Sqrt[2], 6]` is `{1, 3/2, 7/5, 17/12, 41/29, 99/70}`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- G. H. Hardy and E. M. Wright, *An Introduction to the Theory of Numbers*, chapter X.
- Source: [`src/contfrac.c`](https://github.com/stblake/mathilda/blob/main/src/contfrac.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_contfrac.c`](https://github.com/stblake/mathilda/blob/main/tests/test_contfrac.c)

## Notes & additional examples

### Notes

- `Convergents[{a0, a1, ...}]` takes the terms of a continued fraction. `Convergents[x]` and `Convergents[x, n]` take a number, and use the terms `ContinuedFraction` gives for it.
- Each convergent `p/q` of a number is closer to it than any other fraction with a denominator up to `q`, apart possibly from the very first.
- The expansion of a quadratic irrational such as `Sqrt[2]` is periodic and infinite, so `Convergents[Sqrt[2]]` stays unevaluated. Give a number of terms.
- See also `ContinuedFraction`, `FromContinuedFraction`, `Rationalize`.
