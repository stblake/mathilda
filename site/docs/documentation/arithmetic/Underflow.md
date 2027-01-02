# Underflow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Underflow[]`**

represents a nonzero number too small to represent: below the exponent range of arbitrary-precision numbers (Exp\[-10.^10\]; a machine result that only underflows a double is kept at machine precision with a wider exponent instead). Emitted with General::unfl; -Underflow\[\] for a negative one. It is not 0: arithmetic on it stays symbolic.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= Exp[10.^25]
Out[1]= Overflow[]

In[2]:= Exp[-10.^10]
Out[2]= Underflow[]

In[3]:= {Exp[800.], MachineNumberQ[Exp[800.]]}
Out[3]= {2.72637*^347, False}

In[4]:= Check[Exp[10.^25], "overflowed"]
Out[4]= "overflowed"
```

### Scope (3)

```mathematica
In[5]:= {Overflow[] + 1, 2 Overflow[], 1/Overflow[], Overflow[] Underflow[]}
Out[5]= {Overflow[], Overflow[], Underflow[], Indeterminate}

In[6]:= {3. Underflow[], 1. + Underflow[], -3 Underflow[], 1/Underflow[], N[Underflow[]]}
Out[6]= {0.0, 1.0, -Underflow[], Overflow[], 0.0}

In[7]:= {Underflow[] == 0, Sign[Underflow[]]}
Out[7]= {False, 1}
```

### Applications (7)

Below the exponent range of arbitrary-precision numbers

```mathematica
In[8]:= Exp[-10.^10]
Out[8]= Underflow[]
```

A result that only underflows a double is promoted instead

```mathematica
In[9]:= Exp[-800.]
Out[9]= 3.66787*^-348
```

Not 0: a tiny positive number

```mathematica
In[10]:= {Underflow[] == 0, Sign[Underflow[]], Underflow[] > 0}
Out[10]= {False, 1, True}
```

Machine arithmetic rounds it to 0.

```mathematica
In[11]:= {3. Underflow[], 1. + Underflow[]}
Out[11]= {0.0, 1.0}
```

Exact arithmetic keeps it symbolic

```mathematica
In[12]:= {-3 Underflow[], Underflow[]^2, Underflow[] + 1}
Out[12]= {-Underflow[], Underflow[], Underflow[] + 1}
```

Its reciprocal is Overflow[], and N gives 0.

```mathematica
In[13]:= {1/Underflow[], N[Underflow[]]}
Out[13]= {Overflow[], 0.0}
```

The General::unfl message goes through the message funnel

```mathematica
In[14]:= Check[Exp[-10.^10], "underflowed"]
Out[14]= "underflowed"
```

## Implementation notes

**Algorithm.** `Underflow[]` is a symbolic result. `Underflow` is `Protected` (`src/attr.c`) and has its docstring set in `system_constants_init` (`src/core.c`). `numeric_underflow_if_zero` (`src/numeric.c`) produces it when an arbitrary-precision computation of a nonzero quantity comes back as an MPFR zero below the exponent range, as in `Exp[-10.^10]`. It issues `General::unfl` through the message funnel and keeps a real sign as `-Underflow[]`. A machine result that only underflows a double is promoted to an extended-exponent number instead (`Exp[-800.]` is `3.66787*10^-348`).

**Data structures.** A zero-argument call, with its arithmetic given by hooks in `src/numeric.c`:

- **`Times`** (`numeric_underflow_times`): a machine factor makes the product a machine `0.`. An exact or MPFR real factor leaves `Underflow[]` and keeps its sign (`-3 Underflow[]` is `-Underflow[]`). An exact `0` gives `0`, and `Overflow[]` gives `Indeterminate`.
- **`Plus`**: an inexact numeric term absorbs it (`1. + Underflow[]` is `1.`), while an exact term leaves the sum symbolic.
- **`Power`**: a positive exact exponent keeps `Underflow[]`, and a negative one gives `Overflow[]`.
- **`N`**: `N[Underflow[]]` is `0.`.

**Complexity / limits.** It is not `0`: `Underflow[] == 0` is `False`, `Sign[Underflow[]]` is `1`, and `Underflow[] > 0` is `True`. Exact arithmetic on it stays symbolic, because the true value is unknown beyond being nonzero and tiny.

- `Protected`. Both are zero-argument expressions with no evaluator of their own. Their behaviour is given by arithmetic rules.
- **Messages.** Producing one issues `General::ovfl` or `General::unfl` through the message funnel, so `Quiet` silences it and `Check` sees it. Internal numeric probes run muted.
- **Overflow arithmetic.** `Plus` and `Times` absorb `Overflow[]`: `Overflow[] + 1`, `2 Overflow[]` and `-Overflow[]` are all `Overflow[]`, so a negative overflow prints as `Overflow[]`. `1/Overflow[]` is `Underflow[]`.
- **Underflow arithmetic.** A machine factor or term rounds it away (`3. Underflow[]` is `0.`, `1. + Underflow[]` is `1.`). An exact or arbitrary-precision real factor keeps it with its sign (`-3 Underflow[]` is `-Underflow[]`), and an exact term leaves the sum symbolic. `Underflow[]^k` is `Underflow[]`, `1/Underflow[]` is `Overflow[]`, `Overflow[] Underflow[]` is `Indeterminate`, and `N[Underflow[]]` is `0.`.
- **Underflow is not zero.** `Underflow[] == 0` is `False`, `Sign[Underflow[]]` is `1`, and `Underflow[] > 0` is `True`.

**Attributes:** `Protected`.

## References

**See also:** [Overflow](../../arithmetic/Overflow/), [Protected](../../expression-information/Protected/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/), [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/), [False](../../control-flow/False/), [True](../../control-flow/True/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)
- Tests: [`tests/test_expintegralei.c`](https://github.com/stblake/mathilda/blob/main/tests/test_expintegralei.c)
- Tests: [`tests/test_hermite_h.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hermite_h.c)
- Tests: [`tests/test_numeric_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_stress.c)

## Notes & additional examples

### Notes

- `Underflow[]` stands for a nonzero number too small for the exponent range of arbitrary-precision numbers. It is announced with `General::unfl`. It is not `0`: `Underflow[] == 0` is `False`, and its sign is `1`.
- A machine result that only underflows a double is promoted to an extended-exponent number instead.
- A machine factor or term rounds it away (`3. Underflow[]` is `0.`, `1. + Underflow[]` is `1.`). Exact arithmetic keeps it symbolic and keeps its sign (`-3 Underflow[]` is `-Underflow[]`). `N[Underflow[]]` is `0.`, and `1/Underflow[]` is `Overflow[]`.
- Attributes: `Protected`.
