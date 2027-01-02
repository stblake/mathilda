# Multinomial

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Multinomial[n1, n2, ...]`**

The multinomial coefficient (n1 + n2 + ...)! / (n1! n2! ...). Two arguments give Binomial\[n1 + n2, n2\]; more give the product of binomials over the partial sums when at most one argument is symbolic. Exact zeros drop out; Multinomial\[\] and Multinomial\[n\] are 1.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Multinomial[2, 3, 4, 5]
Out[1]= 2522520

In[2]:= Multinomial[a, 2]
Out[2]= 1/2 (1 + a) (2 + a)

In[3]:= Multinomial[1.5, 2, a]
Out[3]= 4.375 Binomial[3.5 + a, a]
```

### Applications (8)

9!/(2! 3! 4!)

```mathematica
In[4]:= Multinomial[2, 3, 4]
Out[4]= 1260
```

The coefficient in the multinomial expansion

```mathematica
In[5]:= Coefficient[(x + y + z)^9, x^2 y^3 z^4]
Out[5]= 1260
```

Two arguments give Binomial[a + 2, 2], expanded

```mathematica
In[6]:= Multinomial[a, 2]
Out[6]= 1/2 (1 + a) (2 + a)
```

One symbolic argument: a product with one Binomial left

```mathematica
In[7]:= Multinomial[2, 3, 4, a]
Out[7]= 1260 Binomial[9 + a, a]
```

Two symbolic arguments among three or more: unevaluated

```mathematica
In[8]:= Multinomial[2, a, b]
Out[8]= Multinomial[2, a, b]
```

Non-integer arguments through Binomial

```mathematica
In[9]:= Multinomial[1/2, -1/2]
Out[9]= 2/Pi
```

Machine arguments

```mathematica
In[10]:= Multinomial[2.5, 1.5]
Out[10]= 5.43249
```

Threads over a list argument

```mathematica
In[11]:= Multinomial[{1, 2, 3}, 2]
Out[11]= {3, 6, 10}
```

## Implementation notes

**Algorithm.** `builtin_multinomial` (`src/numbertheory/multinomial.c`) first drops every exact zero (`multinomial_is_exact_zero`) and counts the arguments that are not explicit numbers. Then:

- **Zero or one argument left.** The answer is `1`.
- **Exactly two.** It returns `Binomial[n1 + n2, n2]`, evaluated, so `Multinomial[a, 2]` expands to `(1 + a)(2 + a)/2`.
- **Three or more, more than one non-numeric.** The call stays. Only the dropped zeros change it, rebuilt by `multinomial_rebuild`.
- **Three or more otherwise.** It builds the binomial factors over the partial sums, `Binomial[n1 + n2, n2] Binomial[n1 + n2 + n3, n3] ...`, keeping a running `Plus`. The product is returned only when at most one factor stays an unevaluated `Binomial` (`multinomial_has_head`).

The arguments arrive sorted, because `Multinomial` is `Orderless`. Every closed form and pole convention therefore comes from `Binomial`: `Multinomial[1/2, -1/2] = 2/Pi`, and a machine argument gives a machine value through `Binomial`.

**Data structures.** Two small `Expr*` arrays: the live arguments and the binomial factors. There is no dedicated buffer kernel. `Multinomial` is `Listable`, so a list argument threads element by element. `Compile[]` lowers it to the same product of binomials at scalar and array shapes. The compiled body sums in the written order, while the interpreter sums in the sorted order, so a machine-real answer can differ in the last bit.

**Complexity / limits.** `k - 1` `Binomial` evaluations for `k` arguments. Exact integers use GMP, so the answer for large arguments is exact (`Multinomial[100, 100, 100]` has 141 digits). Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.

- `Protected`, `Listable`, `NumericFunction`, `Orderless`.
- Evaluated as the product of binomials over the partial sums of the sorted
  arguments, `Binomial[n1 + n2, n2] Binomial[n1 + n2 + n3, n3] ...`, so it
  inherits `Binomial`'s closed forms and pole conventions:
  `Multinomial[-5, 2, 1] = -12`, `Multinomial[1/2, -1/2] = 2/Pi`.
- Exact zeros drop out (`Multinomial[a, b, 0]` is `Binomial[a + b, b]`).
  `Multinomial[]` and `Multinomial[x]` are `1`.
- Two arguments always give `Binomial[n1 + n2, n2]`.
- Three or more give the product only when at most one argument is not an
  explicit number and at most one binomial stays unevaluated:
  `Multinomial[2, 3, 4, a] = 1260 Binomial[9 + a, a]`,
  `Multinomial[1, 1/3, 1/5] = 23/15 Binomial[8/15, 1/3]`. Otherwise the call
  stays (`Multinomial[2, a, b]`, `Multinomial[1, E, Pi]`,
  `Multinomial[1/5, 1/3, 1/2]`). These rules were measured against the
  reference.
- `Compile[]` lowers it to the same product of binomials, at scalar and array
  shapes. A compiled body sums in the written order, while the interpreter sums
  in the sorted order, so a machine-real answer can differ in the last bit.

**Attributes:** `Listable`, `NumericFunction`, `Orderless`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Orderless](../../expression-information/Orderless/), [Binomial](../../arithmetic/Binomial/)

- Source: [`src/numbertheory/multinomial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/multinomial.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)

## Notes & additional examples

### Notes

- `Multinomial[n1, n2, ...]` is `(n1 + n2 + ...)!/(n1! n2! ...)`, evaluated as a product of binomials over the partial sums of the sorted arguments. It therefore inherits `Binomial`'s closed forms and pole conventions.
- Exact zeros drop out, and `Multinomial[]` and a single argument give `1`. Two arguments always give `Binomial[n1 + n2, n2]`. Three or more give a product only when at most one argument is symbolic and at most one binomial stays unevaluated. Otherwise the call stays.
- `Compile[]` lowers it at scalar and array shapes. A compiled sum runs in the written order and the interpreter's in sorted order, so a machine answer can differ in the last bit.
- Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.
