# True

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`True`**

is the truth value true. Tests such as 1 \< 2 and EvenQ\[2\] give it, and And, Or, Not and If act on it.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Tests that succeed give True

```mathematica
In[1]:= {1 < 2, EvenQ[4], a === a}
Out[1]= {True, True, True}
```

How the logical functions treat it

```mathematica
In[2]:= {True && x, True || x, !True}
Out[2]= {x, True, False}
```

```mathematica
In[3]:= If[True, "yes", "no"]
Out[3]= "yes"

In[4]:= Select[{3, 8, 5}, True &]
Out[4]= {3, 8, 5}
```

Counting the tests that succeeded

```mathematica
In[5]:= Count[PrimeQ[Range[20]], True]
Out[5]= 8
```

```mathematica
In[6]:= Pick[{a, b, c}, {True, False, True}]
Out[6]= {a, c}
```

Or stops at the first True

```mathematica
In[7]:= True || Print["not evaluated"]
Out[7]= True
```

An undecided test is neither True nor False

```mathematica
In[8]:= {TrueQ[x == 1], x == 1}
Out[8]= {False, x == 1}
```

```mathematica
In[9]:= Attributes[True]
Out[9]= {Locked, Protected}
```

## Implementation notes

**What it is.** `True` is an ordinary symbol with no value and no C handler. Its name is interned once as `SYM_True` in `sym_names.c`, so C code recognises it by comparing pointers and returns it with `expr_new_symbol(SYM_True)`.

**What reads it.** `builtin_and`, `builtin_or` and `builtin_not` in `boolean.c` fold it; `If`, `Which` and `TrueQ` in `cond.c` and the loops in `iter.c` test for it; the pattern matcher accepts a `/;` guard (`guard_all_true`) or a `?test` (`apply_pattern_test`) in `match.c` only when the result is exactly this symbol.

**Attributes.** The table in `attr.c` gives it `Protected`, and `attr_seed_locked` adds `Locked` at startup. An assignment to it issues `Set::wrsym`. A Boolean `NDArray` stores the value as a byte and shows it as this symbol.

**Attributes:** `Locked`, `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_mapindexed.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mapindexed.c)

## Notes & additional examples

### Notes

- `True` is a symbol without a value. Tests and comparisons give it, and `If`, `And`, `Or`, `Not`, `While`, `Select` and `/;` act on it.
- It is not a number: `True + 1` stays as it is. `Boole` converts it to 1.
- `If` and `/;` accept only the symbol `True` itself as success.
- Attributes: `Locked`, `Protected`, so it cannot be assigned or changed.
