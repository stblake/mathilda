# Verbatim

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Verbatim[expr]`**

is a pattern object that matches expr taken literally: the pattern constructs inside expr (Blank, Pattern, ...) are not interpreted, so Verbatim\[x\_\] matches only the literal expression x\_.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The pattern x_ itself, taken as an expression

```mathematica
In[1]:= MatchQ[x_, Verbatim[x_]]
Out[1]= True
```

The blank has lost its meaning

```mathematica
In[2]:= {MatchQ[5, x_], MatchQ[5, Verbatim[x_]]}
Out[2]= {True, False}
```

```mathematica
In[3]:= {x_, x, 7} /. Verbatim[x_] -> "found"
Out[3]= {"found", x, 7}
```

Without Verbatim all three would match

```mathematica
In[4]:= Cases[{f[_], f[1], f[a]}, f[Verbatim[_]]]
Out[4]= {f[_]}
```

Only the head is taken literally: this finds the names of patterns

```mathematica
In[5]:= Cases[{x_, y_Integer, 3}, Verbatim[Pattern][s_, _] :> s]
Out[5]= {x, y}
```

Removing the expression with the bar, not a and b

```mathematica
In[6]:= DeleteCases[{a | b, a, b}, Verbatim[a | b]]
Out[6]= {a, b}
```

```mathematica
In[7]:= Cases[{a .., a, {a}}, Verbatim[Repeated][e_] :> e]
Out[7]= {a}

In[8]:= Hold[_ + 1] /. Verbatim[_] -> z
Out[8]= Hold[z + 1]

In[9]:= MatchQ[HoldPattern[x_], Verbatim[HoldPattern[x_]]]
Out[9]= True

In[10]:= Attributes[Verbatim]
Out[10]= {Protected}
```

## Implementation notes

**Definition.** `Verbatim[expr]` is a pattern object that matches `expr` taken
**literally**: the pattern constructs inside `expr` (`Blank`, `Pattern`, ...) are
*not* interpreted, so `Verbatim[x_]` matches only the literal expression `x_` (i.e.
`Pattern[x, Blank[]]`), not an arbitrary expression. It has no builtin and no
rewrite rule of its own — it is a directive to the matcher — and it is `Protected`.
The docstring lives centrally in `info.c`.

**Representation.** `Verbatim` is recognised structurally inside `match_internal`
(`src/match.c`): when the pattern node is a one-argument function whose head is the
interned `SYM_Verbatim`, the matcher succeeds iff the subject is **structurally
equal** to the wrapped argument — `expr_eq(expr, Verbatim_arg)` — and then threads
the parent continuation; otherwise it fails. Because the test is `expr_eq`, no
variable is bound and no sub-pattern is interpreted. `Verbatim` sits alongside the
other matcher-transparent heads (`HoldPattern`, `Longest`/`Shortest`), and the
matcher's "is this a pattern object?" guard knows `SYM_Verbatim` so a literal
pattern expression is still reachable as subject matter.

**Usage & limits.** Use it wherever you must match or replace an expression that
*is itself* a pattern — searching a list for a literal `x_ + y_`, or rewriting the
symbol `_` as data rather than as `Blank[]`. Being an exact structural equality, it
binds nothing: `Verbatim[p]` never captures, so there is nothing to reuse on the
right-hand side of a rule beyond the literal match. It is a single-argument form.

**Attributes:** `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_audit_pattern_matching.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_pattern_matching.c)
- Tests: [`tests/test_audit_scoping_constructs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_scoping_constructs.c)
- Tests: [`tests/test_dispatch_slot_keys.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dispatch_slot_keys.c)
- Tests: [`tests/test_freeq_memberq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_freeq_memberq.c)

## Notes & additional examples

### Notes

- `Verbatim[expr]` matches only an expression that is the same as `expr`. Blanks, names, `|`, `..` and the other pattern constructs inside have no special meaning.
- It is used to work with rules and definitions as data. To match any expression with a pattern head, put `Verbatim` around the head only, as in `Verbatim[Pattern][s_, _]`.
- The argument is evaluated. `HoldPattern` prevents evaluation but keeps the meaning of the blanks.
- Attributes: `Protected`.
