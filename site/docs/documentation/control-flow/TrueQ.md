# TrueQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TrueQ[expr]`**

yields True if expr is True, and False otherwise.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Anything but True gives False

```mathematica
In[1]:= {TrueQ[True], TrueQ[False], TrueQ[x]}
Out[1]= {True, False, False}
```

The argument is evaluated first

```mathematica
In[2]:= TrueQ[1 < 2]
Out[2]= True
```

An undecided test counts as not true

```mathematica
In[3]:= {TrueQ[a == b], a == b}
Out[3]= {False, a == b}
```

With TrueQ an If always chooses a branch

```mathematica
In[4]:= {If[flag, "on", "off"], If[TrueQ[flag], "on", "off"]}
Out[4]= {If[flag, "on", "off"], "off"}
```

A switch that is off unless it is set

```mathematica
In[5]:= f[x_] := "verbose" /; TrueQ[$verbose]; f[x_] := "short"; {f[1], Block[{$verbose = True}, f[1]]}
Out[5]= {"short", "verbose"}
```

A list is not the symbol True

```mathematica
In[6]:= TrueQ[{True, True}]
Out[6]= False
```

False means not known to be true: this equation is an identity

```mathematica
In[7]:= TrueQ[Sin[x]^2 + Cos[x]^2 == 1]
Out[7]= False
```

```mathematica
In[8]:= TrueQ[Simplify[Sin[x]^2 + Cos[x]^2 == 1]]
Out[8]= True

In[9]:= Select[{1, a, 5, b}, TrueQ[# > 2] &]
Out[9]= {5}

In[10]:= Attributes[TrueQ]
Out[10]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_trueq` takes one argument. The head has no Hold attribute, so the evaluator has already evaluated the argument to its fixed point. The handler compares the result with the interned symbol `True`, which is a comparison of two pointers, and returns `True` or `False`. Everything else gives `False`: a symbol, a number, a list of truth values, or a comparison that could not be decided. No attempt is made to prove the expression with `Simplify` or with the current assumptions. With a number of arguments other than one, `TrueQ::argx` is issued and the call stays unevaluated.

**Data structures.** None.

**Complexity / limits.** O(1) after the evaluation of the argument. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/)

- Source: [`src/cond.c`](https://github.com/stblake/mathilda/blob/main/src/cond.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_bertrand_vs_trager.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bertrand_vs_trager.c)
- Tests: [`tests/test_boolean.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boolean.c)
- Tests: [`tests/test_bronstein_general_integrate.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_general_integrate.c)

## Notes & additional examples

### Notes

- `TrueQ[expr]` is `True` if `expr` evaluates to the symbol `True`, and `False` in every other case. It never stays unevaluated.
- `If` with an undecided condition stays unevaluated; `TrueQ` around the condition sends such cases to the second branch. Note that `False` then also covers "could not be decided".
- Attributes: `Protected`.
