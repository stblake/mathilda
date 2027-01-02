# Pattern

!!! warning "Status: Partial"
    implemented with documented limitations or caveats; some argument forms fall through to symbolic/unevaluated output.

## Description

**`Pattern[x, patt], written x:patt`**

is a pattern that matches what patt matches and gives the match the name x. x\_ stands for Pattern\[x, Blank\[\]\].

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The name x stands for what the blank matched

```mathematica
In[1]:= {f[1], f[2]} /. f[x_] :> x + 10
Out[1]= {11, 12}
```

All three are the object Pattern[name, pattern]

```mathematica
In[2]:= {FullForm[x_], FullForm[x_Integer], FullForm[x : {_, _}]}
Out[2]= {Pattern[x, Blank[]], Pattern[x, Blank[Integer]], Pattern[x, List[Blank[], Blank[]]]}
```

The colon gives a name to any pattern

```mathematica
In[3]:= {{1, 2}, 3, 4} /. p : {_, _} :> total[p]
Out[3]= {total[{1, 2}], 3, 4}
```

The same name twice: both parts must be the same

```mathematica
In[4]:= {f[1, 2], f[3, 3]} /. f[x_, x_] :> x^2
Out[4]= {f[1, 2], 9}
```

```mathematica
In[5]:= same[x_, x_] := True; same[_, _] := False; {same[a, a], same[a, b], same[1, 1.]}
Out[5]= {True, False, False}
```

Also in different levels

```mathematica
In[6]:= Cases[{{1, {1, 2}}, {1, {3, 2}}}, {x_, {x_, _}}]
Out[6]= {{1, {1, 2}}}
```

A value of y does not matter in the pattern, and matching does not change it

```mathematica
In[7]:= y = 3; {MatchQ[4, y_], y}
Out[7]= {True, 3}
```

A whole and one of its parts

```mathematica
In[8]:= Cases[{{1, 2}, {3, 4}}, u : {v_, _} :> {v, u}]
Out[8]= {{1, {1, 2}}, {3, {3, 4}}}
```

```mathematica
In[9]:= fib[n : 0 | 1] := n; fib[n_] := fib[n - 1] + fib[n - 2]; Array[fib, 8]
Out[9]= {1, 1, 2, 3, 5, 8, 13, 21}

In[10]:= (a + b)^2 /. (p_ + q_)^2 :> p^2 + 2 p q + q^2
Out[10]= a^2 + 2 a b + b^2
```

The name is held, the pattern is not

```mathematica
In[11]:= Attributes[Pattern]
Out[11]= {HoldFirst, Protected}
```

## Implementation notes

**What it is.** `Pattern[name, patt]` is a pattern object without a C handler. The parser builds it from `x_`, `x__`, `x___` and `x : patt`. The attribute `HoldFirst` protects the name from being replaced by a value of the symbol.

**What reads it.** `match_internal_impl` in `match.c` binds the name to the expression in the `MatchEnv` of the current match, and then matches `patt`. If the name already has a binding, the new expression must be equal to it (`expr_eq`); otherwise this way of matching fails. Bindings made on a path that fails are undone. For a pattern that takes several arguments the name is bound to a `Sequence` of them.

After a match `replace_bindings` inserts the values into the right-hand side of the rule. Names of inner scoping constructs such as `Module` and `Function` are respected.

**Limits.** Repeated names cost one comparison of expressions for each attempt. Attributes: `HoldFirst`, `Protected`.

**Attributes:** `HoldFirst`, `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_audit_scoping_constructs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_scoping_constructs.c)
- Tests: [`tests/test_backtrack.c`](https://github.com/stblake/mathilda/blob/main/tests/test_backtrack.c)
- Tests: [`tests/test_condition_downvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_condition_downvalue.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)

## Notes & additional examples

### Notes

- `x_` is short for `Pattern[x, Blank[]]`. `name : patt` is the general form.
- In a rule or definition the name is replaced in the right-hand side by the matched expression. For `x__` and `x___` that is a sequence.
- A name that occurs several times must match exactly the same expression each time: `1` and `1.` are different.
- The name must be a symbol. With `:=` and `:>` it is local to the rule; with `=` and `->` the right-hand side is evaluated first, with a value the symbol may have.
- `a : b : c` in a definition gives the default value `c`, see `Optional`.
- Attributes: `HoldFirst`, `Protected`.
