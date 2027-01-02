# Evaluate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Evaluate[expr]`**

causes expr to be evaluated even if it appears as the argument of a function whose attributes specify that it should be held unevaluated.

<details>
<summary>Notes</summary>

Evaluate only overrides HoldFirst, HoldRest, and HoldAll attributes when it appears directly as the head of the function argument that would otherwise be held. Evaluate does not override HoldAllComplete. Evaluate with other than one argument reduces to Sequence: Evaluate\[\] gives Sequence\[\] and Evaluate\[a, b\] gives Sequence\[a, b\].

</details>

## Examples (20)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (11)

```mathematica
In[1]:= Evaluate[1+1]
Out[1]= 2

In[2]:= Hold[Evaluate[1+1], 2+2]
Out[2]= Hold[2, 2 + 2]

In[3]:= Hold[Evaluate[1+1], Evaluate[2+2], Evaluate[3+3]]
Out[3]= Hold[2, 4, 6]

In[4]:= Hold[f[Evaluate[1+2]]]
Out[4]= Hold[f[Evaluate[1 + 2]]]

In[5]:= Hold[Evaluate[Sin[Pi/6]]]
Out[5]= Hold[1/2]

In[6]:= Hold[Evaluate[2^10]]
Out[6]= Hold[1024]

In[7]:= HoldForm[Evaluate[1+1]]
Out[7]= 2

In[8]:= Hold[Evaluate[Length[{a,b,c}]]]
Out[8]= Hold[3]

In[9]:= Evaluate[Head[{1,2,3}]]
Out[9]= List

In[10]:= Evaluate[]
Out[10]= Sequence[]

In[11]:= Hold[Evaluate[1+1, 2+2]]
Out[11]= Hold[2, 4]
```

### Applications (9)

Force one argument of a function that holds its arguments

```mathematica
In[12]:= Hold[1 + 1, Evaluate[1 + 1]]
Out[12]= Hold[1 + 1, 2]
```

It must be the whole argument; deeper down it has no effect

```mathematica
In[13]:= Hold[f[Evaluate[1 + 1]]]
Out[13]= Hold[f[Evaluate[1 + 1]]]
```

Outside a held position it does nothing

```mathematica
In[14]:= Evaluate[1 + 1]
Out[14]= 2
```

Several arguments are spliced in

```mathematica
In[15]:= f[Evaluate[a, b]]
Out[15]= f[a, b]
```

The value of a variable

```mathematica
In[16]:= x = 7; Hold[Evaluate[x], x]
Out[16]= Hold[7, x]
```

Compute the right-hand side when the definition is made

```mathematica
In[17]:= SetDelayed[p[t_], Evaluate[Expand[(1 + t)^2]]]; DownValues[p]
Out[17]= {HoldPattern[p[t_]] :> 1 + 2 t + t^2}
```

Pass a stored list of symbols to a function that holds its argument

```mathematica
In[18]:= names = {a, b}; SetAttributes[Evaluate[names], Flat]; Attributes[{a, b}]
Out[18]= {{Flat}, {Flat}}
```

Differentiate once, before the function is applied

```mathematica
In[19]:= Function[t, Evaluate[D[t^3, t]]]
Out[19]= Function[t, 3 t^2]
```

No effect under HoldAllComplete

```mathematica
In[20]:= HoldComplete[Evaluate[1 + 1]]
Out[20]= HoldComplete[Evaluate[1 + 1]]
```

## Implementation notes

**Algorithm.** The work is done by the evaluator. While `evaluate_step_core` in `src/eval.c`
collects the arguments of a call, each argument that the hold attributes protect is checked for
the head `Evaluate`. If it is found, and the function does not have `HoldAllComplete`, the
content is evaluated and the wrapper dropped. With zero or several arguments each one is
evaluated and the results are wrapped in `Sequence`, which the next pass splices into the
argument list.

In a position that is not held, `Evaluate[expr]` is an ordinary function call.
`builtin_evaluate` in `src/core.c` then returns its argument, which has already been evaluated,
or a `Sequence` of several.

**Complexity / limits.** One head comparison per held argument, besides the evaluation itself.
Nested occurrences such as `Hold[f[Evaluate[x]]]` are not searched for. Attribute: `Protected`.

- `Protected`.
- `Evaluate` only overrides `HoldFirst`, `HoldRest`, and `HoldAll` attributes when it appears directly as the head of the function argument that would otherwise be held.
- `Evaluate` does not override `HoldAllComplete`.
- `Evaluate` works only on the first level, directly inside a held function. It does not penetrate into deeper subexpressions.
- Outside of held contexts, `Evaluate` acts as identity.
- `Evaluate` with any number of arguments other than one reduces to `Sequence`: `Evaluate[]` gives `Sequence[]` and `Evaluate[a, b]` gives `Sequence[a, b]`. The resulting `Sequence` then splices wherever it appears, so `Hold[Evaluate[]]` gives `Hold[]` and `Hold[Evaluate[1+1, 2+2]]` gives `Hold[2, 4]`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [HoldFirst](../../expression-information/HoldFirst/), [HoldRest](../../expression-information/HoldRest/), [HoldAll](../../expression-information/HoldAll/), [HoldAllComplete](../../expression-information/HoldAllComplete/), [Sequence](../../expression-information/Sequence/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_scoping_constructs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_scoping_constructs.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)

## Notes & additional examples

### Notes

`Evaluate[expr]` makes `expr` evaluate in an argument position that would otherwise be held. It is
recognised only as the head of a whole argument. Functions with the attribute
`HoldAllComplete` ignore it. To insert a value deeper inside a held expression, use `With` or a
replacement rule.

The opposite, `Unevaluated`, keeps an argument from being evaluated by an ordinary function.
