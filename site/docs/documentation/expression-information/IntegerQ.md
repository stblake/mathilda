# IntegerQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IntegerQ[expr]`**

gives True if expr is an Integer or BigInt, False otherwise.

<details>
<summary>Notes</summary>

Returns False on rationals with denominator \> 1, reals, and symbolic expressions (even those that are integer-valued, e.g. 2 Pi / Pi).

</details>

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

An integer

```mathematica
In[11]:= IntegerQ[5]
Out[11]= True
```

Integers of any size count

```mathematica
In[12]:= IntegerQ[2^200]
Out[12]= True
```

An approximate number is not an integer, whatever its value

```mathematica
In[13]:= IntegerQ[5.]
Out[13]= False
```

The argument is evaluated first, here to 2

```mathematica
In[14]:= IntegerQ[6/3]
Out[14]= True
```

A symbol is not an explicit integer, so the answer is False

```mathematica
In[15]:= IntegerQ[x]
Out[15]= False
```

Restricting a definition to integers

```mathematica
In[16]:= f[n_?IntegerQ] := n!; {f[5], f[5/2]}
Out[16]= {120, f[5/2]}
```

The perfect squares

```mathematica
In[17]:= Select[Range[30], IntegerQ[Sqrt[#]] &]
Out[17]= {1, 4, 9, 16, 25}
```

Fermat's test for primes

```mathematica
In[18]:= Select[Range[5, 13], IntegerQ[(2^# - 2)/#] &]
Out[18]= {5, 7, 11, 13}
```

Element leaves an undecided question open

```mathematica
In[19]:= {IntegerQ[n], Element[n, Integers]}
Out[19]= {False, Element[n, Integers]}
```

## Implementation notes

**Algorithm.** `builtin_integerq` returns `True` exactly when `expr_is_integer_like` accepts
the evaluated argument: the node is a 64-bit integer (`EXPR_INTEGER`) or a GMP integer
(`EXPR_BIGINT`). Everything else returns `False`, including approximate numbers with an
integral value and symbolic expressions that happen to equal an integer but have not been
simplified to one.

**Complexity / limits.** Constant time: one comparison of a type tag, independent of the size
of the integer. Assumptions are not consulted; `Element[n, Integers]` is the function that
uses them. A call with another number of arguments stays unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [AtomQ](../../expression-information/AtomQ/), [NumberQ](../../expression-information/NumberQ/), [StringQ](../../expression-information/StringQ/), [MachineNumberQ](../../expression-information/MachineNumberQ/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/), [Complex](../../arithmetic/Complex/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)

## Notes & additional examples

### Notes

`IntegerQ[expr]` gives `True` if `expr` is an explicit integer and `False` otherwise; it never
stays unevaluated for one argument. It tests the form of the value, so assumptions such as
`Element[n, Integers]` have no effect on it. In a pattern, `n_Integer` accepts the same
expressions as `n_?IntegerQ` without calling a function.
