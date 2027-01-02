# Boole

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Boole[expr]`**

yields 1 if expr is True and 0 if it is False.

**`Boole[expr]`**

remains unchanged if expr is neither True nor False.

**`Boole[expr]`**

is effectively equivalent to If\[expr, 1, 0\].

<details>
<summary>Notes</summary>

Boole is also known as the Iverson bracket, indicator function, and characteristic function. Boole is typically used to express integrals and sums over regions given by logical combinations of predicates, and as a dummy-variable encoding for categorical variables in statistics. Boole has attributes {Listable, Protected}, so Boole\[{e1, e2, ...}\] automatically threads to {Boole\[e1\], Boole\[e2\], ...}.

</details>

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= {Boole[False], Boole[True]}
Out[1]= {0, 1}

In[2]:= Boole[{True, False, True, True, False}]
Out[2]= {1, 0, 1, 1, 0}

In[3]:= Boole[x]
Out[3]= Boole[x]

In[4]:= Total[Boole[# > 0 & /@ {-1, 2, -3, 4, 5}]]
Out[4]= 3
```

### Applications (12)

```mathematica
In[5]:= {Boole[True], Boole[False]}
Out[5]= {1, 0}
```

The argument is evaluated first

```mathematica
In[6]:= Boole[3 > 2]
Out[6]= 1
```

It stays as it is while the condition is undecided

```mathematica
In[7]:= Boole[x > 0]
Out[7]= Boole[x > 0]
```

```mathematica
In[8]:= Boole[x > 0] /. x -> 5
Out[8]= 1
```

It threads over lists

```mathematica
In[9]:= Boole[{True, False, True}]
Out[9]= {1, 0, 1}
```

```mathematica
In[10]:= Table[Boole[PrimeQ[n]], {n, 1, 12}]
Out[10]= {0, 1, 1, 0, 1, 0, 1, 0, 0, 0, 1, 0}
```

Counting the primes up to 100

```mathematica
In[11]:= Total[Boole[PrimeQ[Range[100]]]]
Out[11]= 25
```

The numbers up to 10 that are coprime to 10

```mathematica
In[12]:= Sum[Boole[GCD[k, 10] == 1], {k, 1, 10}]
Out[12]= 4
```

A sum over the multiples of 3 only

```mathematica
In[13]:= Sum[Boole[Mod[k, 3] == 0] k^2, {k, 1, 10}]
Out[13]= 126
```

The length of the region where the condition holds

```mathematica
In[14]:= Integrate[Boole[x^2 < 2], {x, -5, 5}]
Out[14]= 2 Sqrt[2]
```

The identity matrix

```mathematica
In[15]:= Table[Boole[i == j], {i, 3}, {j, 3}]
Out[15]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}
```

Only True and False are converted, so this stays

```mathematica
In[16]:= Boole[1]
Out[16]= Boole[1]
```

## Implementation notes

**Algorithm.** `builtin_boole` takes one argument and looks at the symbol it has evaluated to: the interned symbol `True` gives the integer 1, `False` gives 0. Any other expression gives `NULL`, so the call stays unevaluated and can be decided later, when a replacement or an assignment settles the condition. The head is `Listable`, so the evaluator threads it over lists before the handler runs. A visible Boolean `NDArray` is an atom and is not threaded; the handler maps its buffer directly to an int64 array of ones and zeros.

`Integrate` and `Sum` recognise `Boole` factors on their own; that code is not part of this function.

**Data structures.** None for a scalar. An array result is one new buffer of the same shape.

**Complexity / limits.** O(1) for a scalar and linear for an array. Attributes: `Listable`, `Protected`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [List](../../lists-and-iteration/List/), [NDArray](../../linear-algebra/NDArray/), [Integer](../../expression-information/Integer/)

- Source: [`src/boolean.c`](https://github.com/stblake/mathilda/blob/main/src/boolean.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)

## Notes & additional examples

### Notes

- `Boole[expr]` is the Iverson bracket: `1` for `True` and `0` for `False`. Anything else stays unevaluated.
- Inside `Sum` and `Integrate` it restricts the range to the points where a condition holds. With `Total` it counts.
- Attributes: `Listable`, `Protected`.
