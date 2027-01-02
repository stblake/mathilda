# UnsameQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

lhs =!= rhs or UnsameQ\[lhs, rhs\] is the negation of SameQ: True iff lhs and rhs are not structurally identical.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= 1 === 1 === 1
Out[1]= True

In[2]:= FullForm[Hold[a =!= b =!= c]]
Out[2]= Hold[UnsameQ[a, b, c]]

In[3]:= 1 =!= 2 =!= 1
Out[3]= False
```

### Applications (11)

```mathematica
In[4]:= {a =!= b, a =!= a}
Out[4]= {True, False}
```

It always decides, where Unequal waits for values

```mathematica
In[5]:= {x =!= y, x != y}
Out[5]= {True, x != y}
```

The same value but not the same expression

```mathematica
In[6]:= {1/2 =!= 0.5, 1/2 != 0.5}
Out[6]= {True, False}
```

A string is not a symbol

```mathematica
In[7]:= "a" =!= a
Out[7]= True
```

With several arguments all of them must differ from each other

```mathematica
In[8]:= {UnsameQ[a, b, c], UnsameQ[a, b, a]}
Out[8]= {True, False}
```

Only the exact integer 1 is kept

```mathematica
In[9]:= DeleteCases[{1, 1., "1"}, e_ /; e =!= 1]
Out[9]= {1}
```

Equal in value, but the sum does not evaluate to 1

```mathematica
In[10]:= Sin[1]^2 + Cos[1]^2 =!= 1
Out[10]= True
```

Reals that differ in the last bit only are the same

```mathematica
In[11]:= {0.3 =!= 0.1 + 0.2, 0.3 =!= 0.3001}
Out[11]= {False, True}
```

A typical test on the structure

```mathematica
In[12]:= toList[e_] := If[Head[e] =!= List, {e}, e]; {toList[5], toList[{5}]}
Out[12]= {{5}, {5}}
```

```mathematica
In[13]:= UnsameQ[]
Out[13]= True

In[14]:= Attributes[UnsameQ]
Out[14]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_unsameq` compares every pair of arguments and gives `False` at the first pair that is the same, `True` if there is none. With fewer than two arguments the result is `True`. The comparison is `sameq_tolerant`, the one `SameQ` uses. It first tries structural equality (`expr_eq`). Two inexact numbers count as the same if they differ by no more than the last bit; the number of decimal digits ignored is the value of ``Internal`$SameQTolerance``. Compound expressions are compared head by head and argument by argument, so the tolerance also applies to numbers inside lists. An exact number is never the same as an inexact one, and nothing is evaluated numerically.

**Data structures.** None. A packed list is unpacked only when it is compared with something that is not structurally equal to it.

**Complexity / limits.** n(n-1)/2 comparisons for n arguments, each at most linear in the size of the expressions. For a long list `DuplicateFreeQ` is the better test. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [SameQ](../../comparisons/SameQ/), [True](../../control-flow/True/)

- Source: [`src/comparisons.c`](https://github.com/stblake/mathilda/blob/main/src/comparisons.c)
- Specification: [`docs/spec/builtins/comparisons.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/comparisons.md)
- Tests: [`tests/test_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_comparisons.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

- `a =!= b` is `UnsameQ[a, b]`, the opposite of `a === b`. It compares the expressions after evaluation and always gives `True` or `False`.
- Use `!=` to ask whether two values differ mathematically, and `=!=` to ask whether two expressions differ in form.
- With fewer than two arguments the result is `True`.
- Attributes: `Protected`.
