# Unevaluated

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Unevaluated[expr]`**

represents the unevaluated form of expr when it appears as the argument to a function.

<details>
<summary>Notes</summary>

f\[Unevaluated\[expr\]\] effectively works by temporarily holding that argument, then evaluating f\[expr\] with the wrapper removed. The wrapper is NOT removed when the argument is held (e.g. when f has HoldAll, HoldFirst, or HoldRest applies) or when f has attribute HoldAllComplete. Sequence expressions directly inside Unevaluated are NOT flattened: Length\[Unevaluated\[Sequence\[a, b\]\]\] gives 2. Unevaluated has attributes {HoldAllComplete, Protected}, so its own argument is itself protected from evaluation, Sequence flattening, and wrapper stripping.

</details>

## Examples (15)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Length[Unevaluated[Plus[5, 6, 7, 8]]]
Out[1]= 4

In[2]:= Length[Unevaluated[Sequence[a, b]]]
Out[2]= 2

In[3]:= Hold[Unevaluated[1+2]]
Out[3]= Hold[Unevaluated[1 + 2]]

In[4]:= SetAttributes[f, HoldAll]; f[Unevaluated[1+2]]
Out[4]= f[Unevaluated[1 + 2]]

In[5]:= HoldComplete[Unevaluated[1+2]]
Out[5]= HoldComplete[Unevaluated[1 + 2]]

In[6]:= Attributes[Unevaluated]
Out[6]= {HoldAllComplete, Protected}
```

### Applications (9)

The sum has three terms; without the wrapper Length would see 6

```mathematica
In[7]:= Length[Unevaluated[1 + 2 + 3]]
Out[7]= 3
```

The structure of an expression that would evaluate

```mathematica
In[8]:= Head[Unevaluated[2^3]]
Out[8]= Power
```

For comparison, the argument is evaluated to the number 8

```mathematica
In[9]:= Length[2^3]
Out[9]= 0
```

With no rule for f to apply, the wrapper is kept

```mathematica
In[10]:= x = 5; f[Unevaluated[x]]
Out[10]= f[Unevaluated[x]]
```

The name of a symbol that has a value

```mathematica
In[11]:= SymbolName[Unevaluated[x]]
Out[11]= "x"
```

Passing on a held argument without evaluating it

```mathematica
In[12]:= depth[e_] := Length[Unevaluated[e]]; SetAttributes[depth, HoldAll]; depth[a b c + 1 + 1]
Out[12]= 3
```

The function receives two arguments as one expression

```mathematica
In[13]:= Length[Unevaluated[Sequence[a, b]]]
Out[13]= 2
```

In a held position the wrapper stays

```mathematica
In[14]:= Hold[Unevaluated[1 + 2]]
Out[14]= Hold[Unevaluated[1 + 2]]
```

It holds its own argument completely

```mathematica
In[15]:= Attributes[Unevaluated]
Out[15]= {HoldAllComplete, Protected}
```

## Implementation notes

**Algorithm.** `Unevaluated` has no C function. The table in `src/attr.c` gives it the attributes
`HoldAllComplete` and `Protected`, so it does not evaluate its own argument. The rest is a pass in
`evaluate_step_core` in `src/eval.c`, which runs after the arguments have been evaluated and
`Sequence` objects spliced. Every argument of the form `Unevaluated[expr]` in a position that was
not held is replaced by `expr`. Then the builtin function or the rules of the head are applied.

The evaluator records which arguments it stripped. If no definition of the head applies, the
wrapper is put back, so that the call is displayed as it was written.

Wrappers in held positions are remembered by address and left alone. Under `HoldAllComplete` the
pass is skipped.

**Complexity / limits.** One head comparison per argument. Only a wrapper that is a whole argument
counts.

- Attributes: `{HoldAllComplete, Protected}`.
- `f[Unevaluated[expr]]` passes `expr` to `f` as if `f` temporarily held that single argument; the `Unevaluated` wrapper is then stripped before `f`'s body runs, effectively yielding `f[expr]` with `expr` unevaluated.
- The wrapper is stripped **only in positions that would otherwise be evaluated** (non-held slots). Its purpose is to make an ordinary head hold an argument it would normally evaluate; stripping removes the wrapper but does **not** force evaluation of the exposed content for that one step, so `Length[Unevaluated[1+2+3]]` gives `3` (Length sees the held `Plus[1,2,3]`, not `6`).
- The wrapper is **not** stripped in a genuinely held slot — when `f` has `HoldAll`, or `HoldFirst`/`HoldRest` applies to that position — because the argument was never going to be evaluated: `Hold[Unevaluated[1+2]]` gives `Hold[Unevaluated[1+2]]`, and with `HoldAll` `f`, `f[Unevaluated[1+2]]` gives `f[Unevaluated[1+2]]`.
- The wrapper is likewise **not** stripped when the enclosing function has `HoldAllComplete` (e.g. `HoldComplete`, or `Unevaluated` itself).
- Stripping happens **after** `Sequence` flattening, so a `Sequence` directly inside `Unevaluated` survives into the argument slot (`Length[Unevaluated[Sequence[a, b]]]` gives `2`).
- Nested `Unevaluated` wrappers are stripped one layer per evaluation step.
- When no rule, builtin or attribute uses the call, the wrappers are put back,
  as in the reference: `f[Unevaluated[1 + 1]]` with `f` undefined stays
  `f[Unevaluated[1 + 1]]` (it evaluated to `f[2]` on the next pass),
  `Hold[Evaluate[f[Unevaluated[1 + 2]]]]` is `Hold[f[Unevaluated[1 + 2]]]`, and
  `FullForm[Unevaluated[1 + 1]]` shows `Unevaluated[Plus[1, 1]]`. A call that
  a rule or builtin does take gets the unevaluated argument
  (`g[x_] := x^2; g[Unevaluated[1 + 1]]` is `4`).
- As a top-level expression, `Unevaluated[expr]` evaluates to itself (because of `HoldAllComplete`).

**Attributes:** `HoldAllComplete`, `Protected`.

## References

**See also:** [HoldAll](../../expression-information/HoldAll/), [HoldFirst](../../expression-information/HoldFirst/), [HoldRest](../../expression-information/HoldRest/), [HoldAllComplete](../../expression-information/HoldAllComplete/), [HoldComplete](../../expression-information/HoldComplete/), [Sequence](../../expression-information/Sequence/)

- Source: [`src/eval.c`](https://github.com/stblake/mathilda/blob/main/src/eval.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)
- Tests: [`tests/test_audit_pattern_matching.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_pattern_matching.c)

## Notes & additional examples

### Notes

`f[Unevaluated[expr]]` calls `f` with `expr` unevaluated, as if `f` had a hold attribute for this one
call. The wrapper is removed before the builtin or the rules of `f` see the argument. What `f`
does with the argument afterwards may still evaluate it.

Use `Unevaluated` for a single call, a hold attribute to protect every call of a function, and
`Hold` to keep an expression unevaluated in a stored result.
