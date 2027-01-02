# Divide

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

x / y or Divide\[x, y\] represents x / y. Machine operands (and machine arrays, elementwise) are divided with ONE rounding, which x / y also gets; anything else is rewritten to Times\[x, Power\[y, -1\]\].

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

```mathematica
In[1]:= 10/4
Out[1]= 5/2

In[2]:= Divide[10, 4]
Out[2]= 5/2

In[3]:= a/b
Out[3]= a/b
```

Lists of equal length divide element by element

```mathematica
In[4]:= Divide[{2, 4, 6}, {1, 2, 3}]
Out[4]= {2, 2, 2}
```

A machine number on either side gives a machine number

```mathematica
In[5]:= Divide[6, 4.]
Out[5]= 1.5
```

Complex numbers stay exact

```mathematica
In[6]:= Divide[2 + 3 I, 1 - I]
Out[6]= -1/2 + 5/2*I
```

A symbolic quotient is stored as a product with a power -1

```mathematica
In[7]:= FullForm[p/q]
Out[7]= Times[p, Power[q, -1]]
```

With the message Power::infy

```mathematica
In[8]:= Divide[1, 0]
Out[8]= ComplexInfinity
```

Repeated division, ((120/2)/3)/4

```mathematica
In[9]:= Fold[Divide, 120, {2, 3, 4}]
Out[9]= 5
```

## Implementation notes

`builtin_divide` (`src/arithmetic.c`) evaluates `Divide[num, den]`. It special-cases numerics: if either operand is a `Real`, it computes a `double` quotient (coercing integer/bigint operands via `mpz_get_d`), emitting `Power::infy` and returning `ComplexInfinity` on a zero denominator. If both are exact integers/rationals (`is_rational`), it forms the reduced rational `n1*d2 / d1*n2` via `make_rational`, handling `x/0 -> ComplexInfinity` and `0/0 -> Indeterminate` with the matching diagnostics. Otherwise it falls back to the symbolic canonical form `Times[num, Power[den, -1]]`, which the evaluator then simplifies. (Divide carries no Hold attributes, so arguments arrive pre-evaluated.)

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Compile](../../control-flow/Compile/)

- Source: [`src/arithmetic.c`](https://github.com/stblake/mathilda/blob/main/src/arithmetic.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)

## Notes & additional examples

### Notes

`x / y` is rewritten by the evaluator to `Times[x, Power[y, -1]]`, so it inherits Times's flattening and ordering; integer quotients auto-reduce to an exact `Rational`.
