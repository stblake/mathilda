# TautologyQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TautologyQ[bf]`**

gives True if the Boolean expression bf is True for every assignment of True/False to its Boolean variables, and False otherwise.

**`TautologyQ[bf, {a1, a2, ...}]`**

uses the variables ai; any other part makes the answer False. Decided by a bit-parallel truth table (up to 28 variables).

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= TautologyQ[p || !p]
Out[1]= True
```

False means that some assignment makes it False

```mathematica
In[2]:= TautologyQ[p || q]
Out[2]= False
```

Modus ponens

```mathematica
In[3]:= TautologyQ[Implies[p && Implies[p, q], q]]
Out[3]= True
```

The law of De Morgan

```mathematica
In[4]:= TautologyQ[Equivalent[!(p && q), !p || !q]]
Out[4]= True
```

Checking a distributive law

```mathematica
In[5]:= TautologyQ[Equivalent[p && (q || r), (p && q) || (p && r)]]
Out[5]= True
```

A converse does not follow

```mathematica
In[6]:= TautologyQ[Implies[Implies[p, q], Implies[q, p]]]
Out[6]= False
```

Any part that is not a connective counts as a variable

```mathematica
In[7]:= TautologyQ[f[x] || !f[x]]
Out[7]= True
```

The two comparisons are separate variables here, so the arithmetic is not seen

```mathematica
In[8]:= TautologyQ[x > 1 || x < 2]
Out[8]= False
```

```mathematica
In[9]:= Simplify[x > 1 || x < 2]
Out[9]= True

In[10]:= TautologyQ[p || !p || q, {p, q}]
Out[10]= True
```

A tautology is an expression whose negation cannot be satisfied

```mathematica
In[11]:= SatisfiableQ[!(p || !p)]
Out[11]= False
```

```mathematica
In[12]:= Attributes[TautologyQ]
Out[12]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_tautologyq` reads the variables, either from the second argument or with `collect_vars`, and runs through the truth table with `bp_table`. The table is computed 64 rows at a time: each variable is a 64-bit word that holds its value in 64 assignments, and `bp_eval` walks the expression once per block and combines the words with bitwise and, or, exclusive or and complement. `visit_all_true` stops at the first block that contains a row with the value false.

If the expression contains a part that is neither a connective nor a truth value nor one of the named variables, `bp_eval` reports it and the answer is `False`.

**Data structures.** One 64-bit word per variable, and the list of variables, which is searched linearly with `expr_eq`.

**Complexity / limits.** At most 2^n/64 walks of the expression for n variables, and n is limited to 28. A tautology needs all of them, a counterexample usually shows early. No logical simplification is tried first. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [SatisfiableQ](../../control-flow/SatisfiableQ/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `TautologyQ[bf]` is `True` if `bf` is `True` for every assignment of `True` and `False` to its variables.
- The variables are the largest parts that are not built from `And`, `Or`, `Not`, `Xor`, `Nand`, `Nor`, `Xnor`, `Implies` and `Equivalent`.
- `TautologyQ[bf, {a1, a2, ...}]` names the variables. If `bf` contains anything else, the answer is `False`.
- At most 28 variables are accepted; with more the call stays unevaluated.
- Attributes: `Protected`.
