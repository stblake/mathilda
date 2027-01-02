# Log2

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Log2[z]`**

The base-2 logarithm of z, Log\[2, z\] = Log\[z\]/Log\[2\]. Exact powers of 2 give integers (Log2\[2^1000\] = 1000, Log2\[1/8\] = -3); other exact or symbolic z gives Log\[z\]/Log\[2\]. Log2\[Infinity\] = Log2\[ComplexInfinity\] = Infinity. A positive machine real uses log2 itself, so Log2\[8.\] is exactly 3.; negative reals give complex values. Packed arrays, NDArray and Compile share that kernel. Listable, NumericFunction.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Log10[100]
Out[1]= 2

In[2]:= Log10[2.]
Out[2]= 0.30103

In[3]:= Log10[x]
Out[3]= Log[x]/Log[10]

In[4]:= Log10[1/1000]
Out[4]= -3

In[5]:= Log2[1024]
Out[5]= 10

In[6]:= Log2[{1., 2., 8.}]
Out[6]= {0.0, 1.0, 3.0}
```

### Applications (5)

Exact powers of two stay exact

```mathematica
In[7]:= Log2[1024]
Out[7]= 10
```

Listable over a vector of powers

```mathematica
In[8]:= Log2[{1, 2, 4, 8, 16}]
Out[8]= {0, 1, 2, 3, 4}
```

The base-2 logarithm of ten to thirty digits

```mathematica
In[9]:= N[Log2[10], 30]
Out[9]= 3.32192809488736234787031942949
```

A positive machine real goes straight to libm log2

```mathematica
In[10]:= Log2[0.1]
Out[10]= -3.32193
```

Derivative through the Log[2, z] definition

```mathematica
In[11]:= D[Log2[x], x]
Out[11]= 1/(x Log[2])
```

## Implementation notes

**Algorithm.** `builtin_log2` is `fixed_base_log(res, "Log2", 2, log2)`, the exact
base-2 twin of `Log10`. Log2[z] = Log[2, z] = Log[z]/Log[2]. A positive finite
machine real goes straight to libm's `log2` — the one-ulp error of
`log(z)/log(2)` at exact powers of two (so `Log2[1024.]` would miss `10.`) is why
the dedicated libm call is used rather than a ratio of logarithms. Exact powers
of two, symbolic, negative, complex, arbitrary-precision, and zero arguments all
fall through to `Log[2, z]`, keeping the two spellings consistent.

**Data structures.** A `double` on the fast arm, else a two-argument `Log[2, z]`
tree. The ND kernel (`UK_FIXED_LOG(Log2, log2, ND_LN2)`, `REG_U`) runs a packed or
visible real `NDArray` element-wise through libm `log2`, escaping a negative or
complex element to `clog(z)/ln(2)`.

**Complexity / limits.** `O(1)` per element; `Compile[]` lowers it at scalar and
rank-1 shapes. `Log2[0]` is `-Infinity`; the negative axis returns the principal
complex value, both from `Log`.

- `Listable`, `NumericFunction`, `Protected`, matching the reference.
- Defined as `Log[10, z]` / `Log[2, z]`, so exact powers of the base are
  exact (`Log10[1000] = 3`, `Log10[1/100] = -2`, `Log2[1/8] = -3`) and a
  symbolic or non-power argument gives the reference's `Log[z]/Log[10]` form.
  Zero, the negative axis, complex and arbitrary-precision arguments follow
  `Log[b, z]` (`Log10[0] = -Infinity`, `Log10[0.] = Indeterminate`,
  `Log10[-1.] = 0. + 1.36438 I`).
- A negative or complex machine argument is `clog(z)/Log[b]` in one rounding,
  the form the packed/NDArray kernels and `Compile[]` use, so the surfaces
  agree bit for bit (`mth_logb_fixed_machine_z`, `src/mth_machine_log.h`).
- A positive machine real is evaluated with libm `log10` / `log2` rather than
  `log(z)/log(b)`, so an exact power stays exact: `Log10[1000.]` is `3.`, not
  `2.9999999999999996`.
- **Exact powers by bit scan** (v0.476). An exact integer `b^k` or `1/b^k` is
  recognised directly (base 2: one popcount; base 10: the trailing-zero count k
  and one comparison with 10^k), so `Log2[2^1000] = 1000` costs 0.6 µs where the
  general `Log[b, z]` power detection cost ~0.24 ms (Log2 of 2^k for k ≤ 10⁴: 2.37 s
  → 6.5 ms, the reference 0.11 s).
- **Limits** (v0.476): `Log2[Infinity] = Log2[ComplexInfinity] = Infinity`,
  `Log2[Indeterminate] = Indeterminate` (the quotient form left `Infinity/Log[2]`),
  and the same for `Log10`. `Log[ComplexInfinity]` is now `Infinity` and
  `Log[Indeterminate]` is `Indeterminate`.
- **Precision tracking** of an arbitrary-precision argument does not use the
  condition number (`Log2[3.`30]` carries 30.1 digits where the reference says
  30.04); this is the general big-float precision model, not specific to `Log2`.
- **Fast paths.** Each has an escaping NDArray kernel (libm `log10`/`log2` on
  the positive axis, `clog(z)/Log[b]` elsewhere, promoting to complex only
  when an element leaves the real axis), so `Log10` threads over a visible
  `NDArray[...]` and a packed real array stays packed. A float64 buffer tries
  the real arm over the whole buffer first and only takes the complex route
  when an element is ≤ 0 (v0.476: packed `Log2` of 10⁶ reals 3.4 ms → 1.4 ms,
  the reference 1.2 ms; `Log10` 3.3 → 2.0 ms). Both lower in
  `Compile[]` (hence auto-compile) at scalar and rank-1 array shape; the
  scalar lowering bails to the interpreter off the positive axis.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Log10](../../elementary-functions/Log10/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Infinity](../../mathematical-constants/Infinity/)

- Source: [`src/logexp.c`](https://github.com/stblake/mathilda/blob/main/src/logexp.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_analytic_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_analytic_review.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_logexp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_logexp.c)

## Notes & additional examples

### Notes

`Log2[z]` is `Log[2, z] = Log[z]/Log[2]`, the base-2 counterpart of `Log10`.
Information-theoretic and computer-science uses — bits of entropy, tree depth,
complexity exponents — want a base-2 logarithm, and spelling it `Log2` both reads
clearly and avoids the one-ulp drift of `Log[z]/Log[2]` at exact powers of two.

Like `Log10`, it carries an `NDArray` kernel and a `Compile[]` lowering, so a
packed buffer or a compiled body evaluates `Log2` on the buffer directly.
