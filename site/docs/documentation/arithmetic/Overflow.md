# Overflow

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Overflow[]`**

represents a number too large to represent: past the exponent range of arbitrary-precision numbers (a machine result that only overflows a double is kept at machine precision with a wider exponent instead). Emitted with General::ovfl. It has no sign: -Overflow\[\] is Overflow\[\], a numeric factor or term is absorbed, and Sign\[Overflow\[\]\] stays unevaluated.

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

Past the exponent range of arbitrary-precision numbers

```mathematica
In[8]:= Exp[10.^25]
Out[8]= Overflow[]
```

A result that only overflows a double is promoted instead

```mathematica
In[9]:= Exp[800.]
Out[9]= 2.72637*^347
```

The promoted value is not a machine number

```mathematica
In[10]:= MachineNumberQ[Exp[800.]]
Out[10]= False
```

The General::ovfl message goes through the message funnel

```mathematica
In[11]:= Check[Exp[10.^25], "overflowed"]
Out[11]= "overflowed"
```

Arithmetic absorbs it

```mathematica
In[12]:= {Overflow[] + 1, 2 Overflow[]}
Out[12]= {Overflow[], Overflow[]}
```

Its reciprocal is Underflow[]

```mathematica
In[13]:= {1/Overflow[], Overflow[] Underflow[]}
Out[13]= {Underflow[], Indeterminate}
```

A zero-argument expression

```mathematica
In[14]:= Head[Overflow[]]
Out[14]= Overflow
```

## Implementation notes

**Algorithm.** `Overflow[]` is a symbolic result, not a builtin with an evaluator. `Overflow` is `Protected` (`src/attr.c`) and has its docstring set in `system_constants_init` (`src/core.c`). It is produced where a magnitude passes even MPFR's exponent range:

- An MPFR result overflows.
- The evaluator's last-resort net `numeric_sanitize_nonfinite` (`src/numeric.c`) meets a machine `+Inf` that no head promoted. The net (`nonfinite_construct`) rewrites `+Inf` to `Overflow[]`, `-Inf` to `Times[-1, Overflow[]]` and NaN to `Indeterminate`. It issues `General::ovfl` through `mth_message_gated`, so `Quiet` silences it and `Check` sees it, while an internal numeric probe stays silent.

A machine result that only overflows a double is not `Overflow[]`. Each head's machine-real path promotes it to an extended-exponent number instead (`Exp[800.]` is `2.72637*10^347`, not a machine number).

**Data structures.** A zero-argument call `Overflow[]`. `Plus` and `Times` absorb it (`is_overflow` in `src/plus.c` and `src/times.c`), so `Overflow[] + 1`, `2 Overflow[]` and `-Overflow[]` all evaluate to `Overflow[]`. The `Underflow[]` rules in `src/numeric.c` pair the two: `1/Overflow[]` is `Underflow[]`, and `Overflow[] Underflow[]` is `Indeterminate`.

**Complexity / limits.** `Overflow[]` carries no magnitude, sign or precision. Comparisons with it stay unevaluated, and `N` leaves it unchanged. A negative overflow cannot be told apart from a positive one: the `-1` that `nonfinite_construct` attaches is absorbed by `Times`, so `-Exp[10.^25]` and `Sinh[-10.^25]` both print `Overflow[]`.

- `Protected`. Both are zero-argument expressions with no evaluator of their own. Their behaviour is given by arithmetic rules.
- **Messages.** Producing one issues `General::ovfl` or `General::unfl` through the message funnel, so `Quiet` silences it and `Check` sees it. Internal numeric probes run muted.
- **Overflow arithmetic.** `Plus` and `Times` absorb `Overflow[]`: `Overflow[] + 1`, `2 Overflow[]` and `-Overflow[]` are all `Overflow[]`, so a negative overflow prints as `Overflow[]`. `1/Overflow[]` is `Underflow[]`.
- **Underflow arithmetic.** A machine factor or term rounds it away (`3. Underflow[]` is `0.`, `1. + Underflow[]` is `1.`). An exact or arbitrary-precision real factor keeps it with its sign (`-3 Underflow[]` is `-Underflow[]`), and an exact term leaves the sum symbolic. `Underflow[]^k` is `Underflow[]`, `1/Underflow[]` is `Overflow[]`, `Overflow[] Underflow[]` is `Indeterminate`, and `N[Underflow[]]` is `0.`.
- **Underflow is not zero.** `Underflow[] == 0` is `False`, `Sign[Underflow[]]` is `1`, and `Underflow[] > 0` is `True`.

**Attributes:** `Protected`.

## References

**See also:** [Underflow](../../arithmetic/Underflow/), [Protected](../../expression-information/Protected/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/), [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/), [False](../../control-flow/False/), [True](../../control-flow/True/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_airyai.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airyai.c)
- Tests: [`tests/test_airybi.c`](https://github.com/stblake/mathilda/blob/main/tests/test_airybi.c)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)

## Notes & additional examples

### Notes

- `Overflow[]` stands for a number too large for even the extended exponent range of arbitrary-precision numbers. It is announced with `General::ovfl`, which `Quiet` silences and `Check` detects.
- A machine result that only overflows a double is not `Overflow[]`: it is promoted to an extended-exponent number that is not a machine number.
- Arithmetic absorbs it: `Overflow[] + 1`, `2 Overflow[]` and `-Overflow[]` are all `Overflow[]`, so the sign of a negative overflow is lost (`-Exp[10.^25]` gives `Overflow[]`). Its reciprocal is `Underflow[]`, and `Overflow[] Underflow[]` is `Indeterminate`.
- Attributes: `Protected`.
