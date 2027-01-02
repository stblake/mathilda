# Alternatives

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Alternatives[p1, p2, ...], written p1 | p2 | ...`**

is a pattern that matches any of the pi.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Either of the two

```mathematica
In[1]:= Cases[{1, a, b, 2, c}, a | b]
Out[1]= {a, b}
```

The alternatives can be patterns

```mathematica
In[2]:= Cases[{1, 2.5, x, 3, "s"}, _Integer | _Real]
Out[2]= {1, 2.5, 3}
```

```mathematica
In[3]:= {a, b, c} /. a | b -> 0
Out[3]= {0, 0, c}
```

Alternatives for the head

```mathematica
In[4]:= Cases[{f[1], g[2], h[3]}, (f | g)[x_] :> x]
Out[4]= {1, 2}
```

One definition for two starting values; the name n stands for the one that matched

```mathematica
In[5]:= fib[n : 0 | 1] := n; fib[n_] := fib[n - 1] + fib[n - 2]; fib[10]
Out[5]= 55
```

Repeated: each element may be a different alternative

```mathematica
In[6]:= MatchQ[{1, 2, 2, 1}, {(1 | 2) ..}]
Out[6]= True
```

The alternatives are tried from left to right; here the first does not match

```mathematica
In[7]:= Replace[{1, 2}, {{x_, 3} | {_, x_} :> x}]
Out[7]= 2
```

```mathematica
In[8]:= DeleteCases[{1, Null, 2, None}, Null | None]
Out[8]= {1, 2}
```

In string patterns too

```mathematica
In[9]:= StringReplace["banana", "a" | "n" -> "x"]
Out[9]= "bxxxxx"
```

The opposite: neither of them

```mathematica
In[10]:= MatchQ[c, Except[a | b]]
Out[10]= True
```

```mathematica
In[11]:= FullForm[a | b | c]
Out[11]= Alternatives[a, b, c]

In[12]:= Attributes[Alternatives]
Out[12]= {Protected}
```

## Implementation notes

**What it is.** `Alternatives[p1, p2, ...]`, written `p1 | p2 | ...`, is a pattern object without a C handler. Outside a pattern it is an inert expression. It is not flat or orderless, so the order of the alternatives is kept.

**What reads it.** `match_internal_impl` in `match.c` tries the alternatives from left to right. For each it matches the expression and then the rest of the surrounding pattern. If the rest fails, the bindings made so far are undone and the next alternative is tried, so a later alternative can succeed where an earlier one matched too early. An alternative may also be a sequence pattern; the function that computes the possible lengths of a pattern takes the smallest and largest length over all alternatives.

The string functions translate the head into an alternation of their own pattern engine.

**Limits.** In the worst case every combination of alternatives in a pattern is tried. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_stringfns.c`](https://github.com/stblake/mathilda/blob/main/tests/test_stringfns.c)

## Notes & additional examples

### Notes

- `p1 | p2 | ...` matches an expression that matches any of the patterns.
- `|` binds more tightly than `->`, `:>` and `/;`, and less tightly than `..`. So `(1 | 2) ..` needs the parentheses.
- If the same name occurs in every alternative, as `x` above, it has a value whichever one matched. A name that occurs only in an alternative that was not used has no value and is replaced by nothing: avoid that.
- `||` is the logical `Or` of conditions and not a pattern.
- Attributes: `Protected`.
