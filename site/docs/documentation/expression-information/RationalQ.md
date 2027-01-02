# RationalQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RationalQ[expr]`**

gives True if expr is an exact rational number, False otherwise.

**`Rational[p, q]. Returns False on reals and on symbolic expressions.`**

<details>
<summary>Notes</summary>

True for an Integer or BigInt (an integer is rational) and for a

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A fraction

```mathematica
In[1]:= RationalQ[3/4]
Out[1]= True
```

Every integer is rational

```mathematica
In[2]:= RationalQ[7]
Out[2]= True
```

An approximate number is not an exact rational

```mathematica
In[3]:= RationalQ[0.75]
Out[3]= False
```

After conversion it is

```mathematica
In[4]:= RationalQ[Rationalize[0.75]]
Out[4]= True
```

A constant gives False

```mathematica
In[5]:= RationalQ[Pi]
Out[5]= False
```

Complex numbers give False

```mathematica
In[6]:= RationalQ[1/2 + I]
Out[6]= False
```

A symbolic quotient is not a number

```mathematica
In[7]:= RationalQ[a/b]
Out[7]= False
```

Which of these sines are rational?

```mathematica
In[8]:= Select[Table[Sin[Pi/n], {n, 1, 6}], RationalQ]
Out[8]= {0, 1, 1/2}
```

The head test alone misses the integers

```mathematica
In[9]:= {RationalQ[2], Head[2] === Rational}
Out[9]= {True, False}
```

## Implementation notes

**Algorithm.** `builtin_rationalq` returns `True` in two cases. Either the evaluated argument
is an integer of any size (`expr_is_integer_like`), or it has the head `Rational` with two
arguments that are both integers. The second check excludes expressions such as
`Rational[x, y]`, which stay unevaluated and are not numbers. Every other argument, including
machine and MPFR reals, gives `False`.

**Representation.** Rational numbers are kept in lowest terms with a positive denominator, and
a denominator of 1 collapses to an integer, so no reduction is needed here.

**Complexity / limits.** Constant time. A call without exactly one argument stays unevaluated.
Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_bronstein_general_field.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_general_field.c)

## Notes & additional examples

### Notes

`RationalQ[expr]` gives `True` if `expr` is an explicit integer or an explicit fraction of two
integers. The pattern `_Rational` matches fractions only, so `RationalQ` is the shorter test
when integers should count. `False` does not mean that a number is irrational: an
approximate number, or an exact expression that has not been simplified, gives `False` too.
