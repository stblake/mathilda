# Literal

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Literal[expr]`**

is an obsolete synonym of HoldPattern: equivalent to expr for pattern matching, with expr kept unevaluated.

<details>
<summary>Notes</summary>

Literal is a distinct symbol -- it prints as Literal, and ReleaseHold does not remove it -- but every pattern consumer (rules, assignments, ReplaceAll, Cases, MatchQ) treats it exactly as HoldPattern. Literal has attributes {HoldAll, Protected}. New code should use HoldPattern.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Cases[{a + b, x^2, a + c}, Literal[_ + _]]
Out[1]= {a + b, a + c}

In[2]:= Hold[1 + 1, 2] /. Literal[1 + 1] -> two
Out[2]= Hold[two, 2]

In[3]:= ReleaseHold[Literal[1 + 1]]
Out[3]= Literal[1 + 1]
```

### Applications (6)

The pattern is held, so it is not simplified to 2 _

```mathematica
In[4]:= Cases[{a + b, x^2, a + c}, Literal[_ + _]]
Out[4]= {a + b, a + c}
```

A held subject matched literally

```mathematica
In[5]:= Hold[1 + 1, 2] /. Literal[1 + 1] -> two
Out[5]= Hold[two, 2]
```

It works on the left-hand side of an assignment

```mathematica
In[6]:= g[Literal[a + b]] := 42; g[a + b]
Out[6]= 42
```

The same answer HoldPattern gives

```mathematica
In[7]:= MatchQ[Unevaluated[1 + 1], Literal[1 + 1]]
Out[7]= True
```

Unlike HoldPattern, ReleaseHold does not remove it

```mathematica
In[8]:= ReleaseHold[Literal[1 + 1]]
Out[8]= Literal[1 + 1]
```

It is a distinct symbol

```mathematica
In[9]:= HoldPattern[x_ + y_] === Literal[x_ + y_]
Out[9]= False
```

## Implementation notes

**Algorithm.** There is no builtin function: `Literal` is a held, protected symbol whose behaviour comes from the matcher. `SYM_IS_HOLDPATTERN(h)` in `sym_names.h` is true for both `SYM_HoldPattern` and `SYM_Literal`, and `match_internal_impl` in `match.c` uses it to look through a one-argument wrapper to its content; `symtab.c`'s rule-generality comparison (`pat_unname`) does the same. The attributes `HoldAll` and `Protected` are set in the `attr.c` startup table.

**Data structures.** The interned name `SYM_Literal` (defined in `sym_names.c`); no storage of its own.

**Complexity / limits.** Same cost as `HoldPattern`, a single pointer comparison per pattern node. It is not removed by `ReleaseHold` and is not `SameQ` to `HoldPattern`, because only the matcher treats the two heads as the same.

- Every pattern consumer treats it exactly as `HoldPattern`: the matcher's
  `SYM_IS_HOLDPATTERN` test accepts both heads, so rules, assignments,
  `ReplaceAll`, `Cases` and `MatchQ` look through it.
- It stays a distinct symbol: it prints as `Literal`, is not `SameQ` to the
  matching `HoldPattern`, and `ReleaseHold` does not remove it.
- Attributes `HoldAll`, `Protected`. New code should use `HoldPattern`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [HoldPattern](../../pattern-matching/HoldPattern/), [ReplaceAll](../../assignment-and-rules/ReplaceAll/), [Cases](../../data-structures/Cases/), [MatchQ](../../pattern-matching/MatchQ/), [SameQ](../../comparisons/SameQ/), [ReleaseHold](../../expression-information/ReleaseHold/), [HoldAll](../../expression-information/HoldAll/), [Protected](../../expression-information/Protected/)

- Source: [`src/sym_names.h`](https://github.com/stblake/mathilda/blob/main/src/sym_names.h)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_package_compat.c`](https://github.com/stblake/mathilda/blob/main/tests/test_package_compat.c)

## Notes & additional examples

### Notes

- An obsolete synonym of `HoldPattern`, kept for old packages: the matcher's `SYM_IS_HOLDPATTERN` test accepts both heads, so every pattern consumer treats them identically.
- It is still a distinct symbol: it prints as `Literal`, is not `SameQ` to the equivalent `HoldPattern`, and `ReleaseHold` does not strip it.
- Attributes: `HoldAll`, `Protected`. New code should use `HoldPattern`.
