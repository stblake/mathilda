# KroneckerDelta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KroneckerDelta[n1, n2, ...]`**

gives 1 when all the ni are equal and 0 when any two are unequal.

**`KroneckerDelta[]`**

is 1 and KroneckerDelta\[n\] is KroneckerDelta\[n, 0\].

<details>
<summary>Notes</summary>

Identical arguments give 1; numbers and numeric quantities compare by value (KroneckerDelta\[1/2, 0.5\] = 1); one unequal pair gives 0 even beside symbols (KroneckerDelta\[x, 1, 2\] = 0). Otherwise it stays unevaluated. Orderless, NumericFunction.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The one-argument form compares with 0

```mathematica
In[1]:= KroneckerDelta[3]
Out[1]= 0
```

Identical arguments are equal even when symbolic

```mathematica
In[2]:= KroneckerDelta[x, x]
Out[2]= 1
```

One provably unequal pair settles the result

```mathematica
In[3]:= KroneckerDelta[1, 2, x]
Out[3]= 0
```

Numbers compare by value, as with Equal

```mathematica
In[4]:= KroneckerDelta[1/2, 0.5]
Out[4]= 1
```

An undecided pair stays unevaluated, sorted because the head is Orderless

```mathematica
In[5]:= KroneckerDelta[y, x]
Out[5]= KroneckerDelta[x, y]
```

The identity matrix

```mathematica
In[6]:= Table[KroneckerDelta[i, j], {i, 3}, {j, 3}]
Out[6]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}
```

Picking out one term of a sum

```mathematica
In[7]:= Sum[KroneckerDelta[i, 3] i^2, {i, 1, 5}]
Out[7]= 9
```

## Algorithm

Mathilda -- KroneckerDelta[n1, n2, ...]: 1 when every ni is equal, 0 when any two are unequal.

```text
  KroneckerDelta[]            1
  KroneckerDelta[n]           KroneckerDelta[n, 0]
  KroneckerDelta[x, x]        1   (identical arguments, symbolic or not)
  KroneckerDelta[1, 2, x]     0   (one provably unequal pair settles it)
  KroneckerDelta[1/2, 0.5]    1   (numbers compare by value, as Equal does)
  KroneckerDelta[x, y]        stays unevaluated
```

A pair is decided only when both sides are numbers or numeric quantities (Pi, Sqrt[2]); Equal settles it, exactly where an exact zero test can. A symbolic pair that is not identical is never guessed.

Attributes: NumericFunction, Orderless, Protected. Not Listable: a List argument is not a number, so KroneckerDelta[{1, 2}, 1] stays unevaluated.

## Implementation notes

**Algorithm.** `builtin_kroneckerdelta` returns 1 with no arguments, and treats one argument as `KroneckerDelta[n, 0]`. With two or more arguments, it compares every pair with `kd_pair`. Structurally identical arguments (`expr_eq`) are equal. Otherwise a pair is decided only when both sides are numbers or numeric quantities (`expr_is_numeric_quantity`, so `Pi` and `Sqrt[2]` count). For those, `Equal` is evaluated, and the pair is equal on `True`, unequal on `False`, and undecided otherwise. Any provably unequal pair gives 0. If every pair is equal the result is 1, and otherwise the call stays unevaluated. A symbolic pair that is not identical is never guessed.

**Data structures.** None beyond the argument array. Each `Equal` probe is a freshly built and freed `Expr`.

**Complexity / limits.** `O(n^2)` pair tests, each as costly as `Equal`. The attributes are `NumericFunction`, `Orderless` and `Protected`, without `Listable`, so a list argument is not a number and the call stays unevaluated. `KroneckerDelta` has no packed or `Compile[]` kernel.

**Attributes:** `NumericFunction`, `Orderless`, `Protected`.

## References

**See also:** [NumericFunction](../../expression-information/NumericFunction/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [Equal](../../comparisons/Equal/)

- Source: [`src/special_functions/kroneckerdelta.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/kroneckerdelta.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_deriv_symbolic_order.c`](https://github.com/stblake/mathilda/blob/main/tests/test_deriv_symbolic_order.c)
- Tests: [`tests/test_mixed_numericalize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mixed_numericalize.c)
- Tests: [`tests/test_nsum.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nsum.c)

## Notes & additional examples

### Notes

- `KroneckerDelta[n1, n2, ...]` is 1 when every argument is equal and 0 when any two are unequal. `KroneckerDelta[]` is 1.
- A pair is decided only when the arguments are identical or both are numeric quantities. Non-identical symbolic arguments are never guessed to be unequal.
- The head is not `Listable`, so `KroneckerDelta[{1, 2}, 1]` stays unevaluated. Attributes: `NumericFunction`, `Orderless`, `Protected`.
- It does not lower in `Compile[]`.
