# Blank

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

\_ or Blank\[\] represents any single expression. \_h or Blank\[h\] represents any single expression with head h.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Matches any single expression

```mathematica
In[1]:= {MatchQ[5, _], MatchQ[f[x, y], _]}
Out[1]= {True, True}
```

With a head: only expressions with that head

```mathematica
In[2]:= {MatchQ[5, _Integer], MatchQ[5., _Integer], MatchQ[g[a], _g]}
Out[2]= {True, False, True}
```

Numbers have the heads Integer, Rational, Real and Complex

```mathematica
In[3]:= Cases[{1, 2.5, "a", x, 1/2, 2 + I}, _Rational | _Complex]
Out[3]= {1/2, 2 + I}
```

How it is stored; the name adds Pattern

```mathematica
In[4]:= {FullForm[_], FullForm[_h], FullForm[x_], FullForm[x_h]}
Out[4]= {Blank[], Blank[h], Pattern[x, Blank[]], Pattern[x, Blank[h]]}
```

One blank for each element that is not needed

```mathematica
In[5]:= Replace[{1, {2}, 3}, {_, x_, _} :> x]
Out[5]= {2}
```

Blanks inside a structure

```mathematica
In[6]:= area[circle[r_]] := Pi r^2; area[square[a_]] := a^2; {area[circle[2]], area[square[3]], area[line[1]]}
Out[6]= {4 Pi, 9, area[line[1]]}
```

One blank is exactly one element

```mathematica
In[7]:= MatchQ[{1, 2}, {_}]
Out[7]= False
```

```mathematica
In[8]:= Count[{{1, 2}, {3}, x, {4, 5}}, {_, _}]
Out[8]= 2

In[9]:= DeleteCases[{1, "a", 2, "b"}, _String]
Out[9]= {1, 2}

In[10]:= Position[{x, 5, {6, y}}, _Integer]
Out[10]= {{2}, {3, 1}}

In[11]:= Attributes[Blank]
Out[11]= {Protected}
```

## Implementation notes

**What it is.** `Blank` is a pattern object without a C handler. The parser turns `_` into `Blank[]`, `_h` into `Blank[h]` and `x_h` into `Pattern[x, Blank[h]]`.

**What reads it.** The matcher in `match.c`. `is_blank` recognises the object and extracts the head, and `blank_head_matches` compares that head with the head of the expression. Atoms have no stored head, so their type decides: machine and large integers have the head `Integer`, machine and arbitrary-precision reals the head `Real`, and strings and symbols their own. `Blank[]` accepts everything. A match uses up exactly one argument, and then the matcher continues with the rest of the pattern.

A definition such as `f[x_Integer]` is more specific than `f[x_]` and is placed before it when rules are stored, whatever the order in which they were entered.

**Limits.** The test takes constant time for a symbol as head. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_backtrack.c`](https://github.com/stblake/mathilda/blob/main/tests/test_backtrack.c)
- Tests: [`tests/test_coefficient_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_coefficient_rules.c)

## Notes & additional examples

### Notes

- `_` is `Blank[]` and `_h` is `Blank[h]`. `x_` gives the matched expression the name `x`.
- `_h` compares the head only. It does not test a property: for that use `_?EvenQ` or a condition with `/;`.
- `_h` needs `h` exactly: `_Real` does not match an integer, and no head stands for all kinds of numbers. Use `_?NumberQ` for that.
- `__` matches one or more expressions and `___` any number.
- Attributes: `Protected`.
