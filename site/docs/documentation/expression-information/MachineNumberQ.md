# MachineNumberQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MachineNumberQ[expr]`**

gives True if expr is a machine-precision real or complex number, and False otherwise.

## Examples (19)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= StringQ["AbC"]
Out[1]= True

In[2]:= StringQ[""]
Out[2]= True

In[3]:= StringQ[123]
Out[3]= False

In[4]:= StringQ[] StringQ::argx: StringQ called with 0 arguments; 1 argument is expected.
```

### Scope (6)

```mathematica
In[5]:= MachineNumberQ[Sin[1000.]]
Out[5]= True
```

Overflows to +inf

```mathematica
In[6]:= MachineNumberQ[Exp[1000.]]
Out[6]= False
```

```mathematica
In[7]:= MachineNumberQ[-29037945.290347]
Out[7]= True
```

MPFR, not machine

```mathematica
In[8]:= MachineNumberQ[N[Pi, 30]]
Out[8]= False
```

```mathematica
In[9]:= MachineNumberQ[1.0 + 2.0 I]
Out[9]= True
```

Exact Gaussian integer

```mathematica
In[10]:= MachineNumberQ[1 + 2 I]
Out[10]= False
```

### Applications (9)

A machine number

```mathematica
In[11]:= MachineNumberQ[1.5]
Out[11]= True
```

An exact integer is not one

```mathematica
In[12]:= MachineNumberQ[3]
Out[12]= False
```

Nor is an arbitrary-precision number

```mathematica
In[13]:= MachineNumberQ[N[Pi, 30]]
Out[13]= False
```

Both parts are machine numbers

```mathematica
In[14]:= MachineNumberQ[1. + 2. I]
Out[14]= True
```

Exact parts

```mathematica
In[15]:= MachineNumberQ[1 + 2 I]
Out[15]= False
```

Too large for a double, so stored with a wider exponent

```mathematica
In[16]:= MachineNumberQ[Exp[1000.]]
Out[16]= False
```

The value is still there

```mathematica
In[17]:= Exp[1000.]
Out[17]= 1.97007*^434
```

Not a number

```mathematica
In[18]:= MachineNumberQ[1.5 x]
Out[18]= False
```

Is a list ready for machine arithmetic?

```mathematica
In[19]:= VectorQ[{1., 2.5, 3.}, MachineNumberQ]
Out[19]= True
```

## Algorithm

Mathilda — numeric evaluation implementation.

See numeric.h for the module-level overview and extensibility notes.

This file implements `N[expr]` / `N[expr, prec]`. Phase 1 targets machine-precision IEEE doubles; Phase 2 (gated behind USE_MPFR) adds MPFR arbitrary precision. Phase-2 extension points are marked with an inline "Phase 2" marker so the eventual additions are obvious.

## Implementation notes

**Algorithm.** `builtin_machinenumberq` accepts two shapes. The first is a real leaf that
`is_machine_real_leaf` approves: node type `EXPR_REAL` and a finite value (`isfinite`). The
second is a complex number, recognised by `is_complex`, whose real and imaginary parts both
pass the same leaf test. Every other argument gives `False`: integers, rationals, MPFR numbers
of any precision, symbols and symbolic expressions. A complex number with one exact and one
machine part is rejected as well.

**Precision.** An MPFR number with exactly 53 bits is still not a machine number. Arithmetic
creates those when a `double` would overflow or lose bits.

**Complexity / limits.** Constant time. A call without exactly one argument stays unevaluated.
Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [AtomQ](../../expression-information/AtomQ/), [NumberQ](../../expression-information/NumberQ/), [IntegerQ](../../expression-information/IntegerQ/), [StringQ](../../expression-information/StringQ/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/), [Complex](../../arithmetic/Complex/)

- Source: [`src/numeric.c`](https://github.com/stblake/mathilda/blob/main/src/numeric.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_betaregularized.c`](https://github.com/stblake/mathilda/blob/main/tests/test_betaregularized.c)

## Notes & additional examples

### Notes

`MachineNumberQ[expr]` gives `True` if `expr` is a real or complex number held in hardware
double precision. Such numbers use the fast arithmetic and can be stored in packed arrays. A
machine result that leaves the range from `$MinMachineNumber` to `$MaxMachineNumber` is kept
as a 53-bit arbitrary-precision number, so the test also shows that a computation went out of
range.
