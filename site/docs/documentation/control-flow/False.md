# False

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`False`**

is the truth value false. Tests that fail, such as 2 \< 1, give it. A test that cannot be decided stays unevaluated instead.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Tests that fail give False

```mathematica
In[1]:= {2 < 1, OddQ[4], a === b}
Out[1]= {False, False, False}
```

How the logical functions treat it

```mathematica
In[2]:= {False && x, False || x, !False}
Out[2]= {False, x, True}
```

```mathematica
In[3]:= If[False, "yes", "no"]
Out[3]= "no"
```

Without a third argument the value is Null

```mathematica
In[4]:= {If[False, 1]}
Out[4]= {Null}
```

And stops at the first False

```mathematica
In[5]:= False && Print["not evaluated"]
Out[5]= False
```

```mathematica
In[6]:= Position[{True, False, True, False}, False]
Out[6]= {{2}, {4}}
```

A loop ends when its test is no longer True

```mathematica
In[7]:= x = 5; While[x > 3, x--]; x
Out[7]= 3
```

Functions ending in Q answer False for a symbol; a comparison waits

```mathematica
In[8]:= {IntegerQ[y], y > 0}
Out[8]= {False, y > 0}
```

```mathematica
In[9]:= Attributes[False]
Out[9]= {Locked, Protected}
```

## Implementation notes

**What it is.** `False` is an ordinary symbol with no value and no C handler. Its name is interned once as `SYM_False` in `sym_names.c`, so C code recognises it by comparing pointers and returns it with `expr_new_symbol(SYM_False)`.

**What reads it.** `And` and `Or` in `boolean.c` fold it, and `And` stops there without evaluating the rest. `If` in `cond.c` takes its second branch only for this symbol; for an undecided condition it stays unevaluated. `While` and `For` in `iter.c`, `TrueQ`, and the guards of the pattern matcher do not look for `False`: for them everything that is not `True` is a failure.

**Attributes.** The table in `attr.c` gives it `Protected`, and `attr_seed_locked` adds `Locked` at startup. An assignment to it issues `Set::wrsym`. A Boolean `NDArray` stores the value as a byte and shows it as this symbol.

**Attributes:** `Locked`, `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_scoping_semantics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_scoping_semantics.c)

## Notes & additional examples

### Notes

- `False` is a symbol without a value. Tests and comparisons give it, and `If`, `And`, `Or`, `Not`, `While`, `Select` and `/;` act on it.
- It is not a number. `Boole` converts it to 0.
- A test that cannot be decided stays unevaluated and is not `False`. `TrueQ` turns such a test into `False`.
- Attributes: `Locked`, `Protected`, so it cannot be assigned or changed.
