# Label

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Label[tag]`**

Marks a point in a CompoundExpression to which control can be transferred with Goto\[tag\]. As a statement it evaluates to Null.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Module[{i = 0, s = 0}, Label[top]; i = i + 1; s = s + i; If[i < 5, Goto[top]]; s]
Out[1]= 15

In[2]:= f[a_] := Module[{x = 1., xp}, Label[begin]; If[Abs[xp - x] < 10^-8, Goto[end]]; xp = x; x = (x + a/x)/2; Goto[begin]; Label[end]; x]; f[2]
Out[2]= 1.41421
```

### Applications (10)

A loop made of a label and a jump back to it

```mathematica
In[3]:= k = 1; Label[again]; k = 2 k; If[k < 100, Goto[again]]; k
Out[3]= 128
```

Reached in the normal flow a label does nothing and gives Null

```mathematica
In[4]:= {Label[here]}
Out[4]= {Null}
```

A jump forwards skips the statements in between

```mathematica
In[5]:= Module[{n = 10}, If[n > 5, Goto[end]]; n = 0; Label[end]; n]
Out[5]= 10
```

Two labels: the algorithm of Euclid

```mathematica
In[6]:= gcd[m_, n_] := Module[{a = m, b = n}, Label[top]; If[b == 0, Goto[done]]; {a, b} = {b, Mod[a, b]}; Goto[top]; Label[done]; a]; gcd[48, 36]
Out[6]= 12
```

Any expression can be a tag

```mathematica
In[7]:= sign[x_] := (If[x < 0, Goto["neg"]]; Return["not negative"]; Label["neg"]; "negative"); {sign[2], sign[-2]}
Out[7]= {"not negative", "negative"}
```

The tag of Goto is evaluated, so it can be computed

```mathematica
In[8]:= c = 0; Label[1]; c++; Goto[If[c < 3, 1, 2]]; Label[2]; c
Out[8]= 3
```

A jump may leave an inner sequence for a label of the outer one

```mathematica
In[9]:= t = 0; (t++; If[t < 4, (Goto[out]; t = 50)]; t = 99); Label[out]; t
Out[9]= 1
```

A jump without a matching label stays as it is, with the message Goto::nolabel

```mathematica
In[10]:= Quiet[Goto[nowhere]]
Out[10]= Goto[nowhere]
```

The first example without a jump

```mathematica
In[11]:= NestWhile[2 # &, 1, # < 100 &]
Out[11]= 128
```

```mathematica
In[12]:= Attributes[Label]
Out[12]= {Protected}
```

## Options & behaviour

**Wave 4 G8.** A Goto inside a Do / While / For / Scan body leaves the loop and reaches a Label in the CompoundExpression around the loop.

## Implementation notes

**Algorithm.** `Label[tag]` marks a jump target inside a `CompoundExpression`.
`Label` is `Protected`. `builtin_label` validates arity (exactly one argument) and
returns `expr_new_symbol(SYM_Null)`, so evaluated as an ordinary statement a
`Label` is a no-op worth `Null`. Its real role is passive: the *raw held*
`Label[tag]` node, as it appears literally in the enclosing `CompoundExpression`,
is what `builtin_compoundexpression` scans for when it consumes a `Goto[tag]`
sentinel (see [Goto](Goto.md)). Tags are compared structurally (conventionally a
literal symbol or integer).

**Data structures.** None of its own; it is a plain two-node `EXPR_FUNCTION` that
`CompoundExpression` reads by position among its statements.

**Complexity / limits.** A `Label` is meaningful only as an explicit element of a
`CompoundExpression`; the matching `Goto` resolves it by a linear scan of that
compound expression's statements, then of enclosing ones. A `Label` reached in
normal top-to-bottom flow simply evaluates to `Null` and execution continues.

- Both are `Protected`. `tag` is evaluated (conventionally a literal symbol or
  integer) and compared structurally to each `Label`'s tag.
- Like `Catch`/`Throw`, `Goto` is implemented by sentinel propagation through the
  evaluator's normal return paths (no `setjmp`/`longjmp`), so a `Goto` fired
  inside a nested call (e.g. an `If` branch) still reaches the enclosing
  `CompoundExpression`. Leak-free.
- A `Goto` loop is a genuine loop with no artificial iteration cap; termination
  is the program's responsibility (as with `While`).
- A `Goto[tag]` that reaches the top level with no matching `Label` anywhere
  emits a `Goto::nolabel` message (stderr) and returns the inert `Goto[tag]`
  node. The message fires only when truly unmatched — a `Goto` that legitimately
  propagates from an inner to an outer `CompoundExpression` mid-evaluation is
  silent.

**Attributes:** `Protected`.

## References

**See also:** [Goto](../../control-flow/Goto/), [CompoundExpression](../../assignment-and-rules/CompoundExpression/), [Null](../../control-flow/Null/), [Protected](../../expression-information/Protected/), [Catch](../../control-flow/Catch/), [Throw](../../control-flow/Throw/), [If](../../control-flow/If/), [While](../../control-flow/While/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_goto_label.c`](https://github.com/stblake/mathilda/blob/main/tests/test_goto_label.c)

## Notes & additional examples

### Notes

- `Label[tag]` marks a place for `Goto[tag]`. It must stand as a separate statement in a sequence `e1; e2; ...`.
- `Goto` looks for the label in the sequence in which it is evaluated and then in the enclosing ones. It cannot jump into an inner sequence.
- Tags are compared as expressions. Symbols, strings and integers are the usual choice.
- `While`, `Do` and `NestWhile` express most loops more clearly.
- Attributes: `Protected`.
