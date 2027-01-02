# AtomQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AtomQ[expr]`**

gives True if expr is an atomic object (Integer, Real, BigInt, Rational, Complex, Symbol, or String), and False if expr is a compound expression of the form head\[...\].

## Examples (18)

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

### Applications (8)

Numbers, symbols and strings are atoms

```mathematica
In[11]:= AtomQ /@ {5, 2.5, x, "text"}
Out[11]= {True, True, True, True}
```

A rational number is an atom although its full form is Rational[1, 2]

```mathematica
In[12]:= AtomQ[1/2]
Out[12]= True
```

So is a complex number

```mathematica
In[13]:= AtomQ[3 + 4 I]
Out[13]= True
```

A sum has parts

```mathematica
In[14]:= AtomQ[1 + x]
Out[14]= False
```

An empty list is an expression with head List

```mathematica
In[15]:= AtomQ[{}]
Out[15]= False
```

An association is an atom

```mathematica
In[16]:= AtomQ[<|a -> 1|>]
Out[16]= True
```

The stopping test of a recursive walk

```mathematica
In[17]:= leaves[e_] := If[AtomQ[e], {e}, Join @@ (leaves /@ List @@ e)]; leaves[a + b^2 Sin[c]]
Out[17]= {a, b, 2, c}
```

As a pattern test

```mathematica
In[18]:= Cases[{1, x, f[x], "s", x + y}, _?AtomQ]
Out[18]= {1, x, "s"}
```

## Implementation notes

**Algorithm.** `builtin_atomq` looks only at the type of its evaluated argument. Anything
that is not stored as a function node (integer, big integer, machine or MPFR real, symbol,
string) gives `True`. Three kinds of node need a rule of their own:

- A packed list is one node in memory but stands for a `List`, so it gives `False`. A
  visible `NDArray[...]` object is an atom.
- A well-formed association gives `True` (`assoc_is_wellformed`).
- `Rational[p, q]` and `Complex[a, b]` give `True` only if `core_is_number_node` accepts
  them: two integers, or two explicit real numbers.

Every other function node gives `False`.

**Complexity / limits.** Constant time; the arguments of the expression are not visited. A
call with zero or several arguments stays unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [NumberQ](../../expression-information/NumberQ/), [IntegerQ](../../expression-information/IntegerQ/), [StringQ](../../expression-information/StringQ/), [MachineNumberQ](../../expression-information/MachineNumberQ/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/), [Complex](../../arithmetic/Complex/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_assoc_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_atomicity.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)
- Tests: [`tests/test_linkedlist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist.c)

## Notes & additional examples

### Notes

`AtomQ[expr]` gives `True` if `expr` cannot be divided into subexpressions: a number of any
kind, a symbol, a string or an association. Everything else of the form `f[...]`, lists
included, gives `False`. The argument is evaluated first, so the answer is about its value.
`AtomQ` always gives `True` or `False` for one argument.
