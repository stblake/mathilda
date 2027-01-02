# NumberQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NumberQ[expr]`**

gives True if expr is an explicit number (Integer, BigInt, Rational, Real, MPFR, or Complex), and False otherwise.  Symbolic constants such as Pi give False; use NumericQ for those.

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

Integers, rationals, reals and complex numbers

```mathematica
In[11]:= NumberQ /@ {3, 2/3, 2.5, 1 + 2 I}
Out[11]= {True, True, True, True}
```

An arbitrary-precision number

```mathematica
In[12]:= NumberQ[N[Pi, 30]]
Out[12]= True
```

A symbol that stands for a number is not an explicit number

```mathematica
In[13]:= NumberQ[Pi]
Out[13]= False
```

The test for having a numerical value

```mathematica
In[14]:= NumericQ[Pi]
Out[14]= True
```

The root is symbolic until it is made approximate

```mathematica
In[15]:= {NumberQ[Sqrt[2]], NumberQ[N[Sqrt[2]]]}
Out[15]= {False, True}
```

A symbol without a value

```mathematica
In[16]:= NumberQ[x]
Out[16]= False
```

Not a number

```mathematica
In[17]:= NumberQ[Infinity]
Out[17]= False
```

Remove the explicit numbers

```mathematica
In[18]:= DeleteCases[{1, a, 2.5, "3", 7/2}, _?NumberQ]
Out[18]= {a, "3"}
```

Accept only a numerical factor

```mathematica
In[19]:= coef[c_?NumberQ x] := c; coef[5 x]
Out[19]= 5
```

## Implementation notes

**Algorithm.** `builtin_numberq` inspects the type of its evaluated argument. The node types
`EXPR_INTEGER`, `EXPR_BIGINT`, `EXPR_REAL` and `EXPR_MPFR` give `True`. A node with the head
`Rational` or `Complex` gives `True` only if `core_is_number_node` confirms that it is a
number: a rational of two integers, or a complex number with two explicit real parts. An
unevaluated `Complex[x, 1]` therefore gives `False`. Everything else gives `False`.

**Relation to NumericQ.** `NumericQ` uses a recursive test, `is_numeric_quantity`, which also
accepts constants and calls of functions with the `NumericFunction` attribute.

**Complexity / limits.** Constant time. A call without exactly one argument stays unevaluated.
Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [AtomQ](../../expression-information/AtomQ/), [IntegerQ](../../expression-information/IntegerQ/), [StringQ](../../expression-information/StringQ/), [MachineNumberQ](../../expression-information/MachineNumberQ/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/), [Complex](../../arithmetic/Complex/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_accuracygoal.c`](https://github.com/stblake/mathilda/blob/main/tests/test_accuracygoal.c)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)

## Notes & additional examples

### Notes

`NumberQ[expr]` gives `True` if `expr` is an explicit number: an integer, a rational, a
machine or arbitrary-precision real, or a complex number made of these. Constants such as
`Pi` and expressions such as `Sqrt[2]` or `Sin[1]` give `False`. Use `NumericQ` to ask whether
an expression stands for a number.
