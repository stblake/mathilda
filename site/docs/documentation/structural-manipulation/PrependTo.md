# PrependTo

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PrependTo[x, elem]`**

prepends elem to the value of x and resets x to the result (x = Prepend\[x, elem\]).

<details>
<summary>Notes</summary>

On a LinkedList the list itself grows at the front in place in O(1) and is returned. PrependTo::llcyc refuses an element that would make a LinkedList contain itself.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= m = Table[i + j, {i, 2}, {j, 2}]; AppendTo[m[[1]], 9]; m
Out[1]= {{2, 3, 9}, {3, 4}}
```

### Applications (7)

Set up a variable

```mathematica
In[2]:= v = {1, 2};
```

The new value is returned

```mathematica
In[3]:= PrependTo[v, 0]
Out[3]= {0, 1, 2}
```

And assigned back to the variable

```mathematica
In[4]:= v
Out[4]= {0, 1, 2}
```

Repeated prepending reverses the order of arrival

```mathematica
In[5]:= pp = {}; Do[PrependTo[pp, i], {i, 4}]; pp
Out[5]= {4, 3, 2, 1}
```

A part of a variable can be extended

```mathematica
In[6]:= m = {{1, 2}, {3, 4}}; PrependTo[m[[1]], 0]; m
Out[6]= {{0, 1, 2}, {3, 4}}
```

An association gets the new key first

```mathematica
In[7]:= as = <|"a" -> 1|>; PrependTo[as, "b" -> 2]; as
Out[7]= <|"b" -> 2, "a" -> 1|>
```

A symbol without a value cannot be changed

```mathematica
In[8]:= PrependTo[unsetVar, 1]
Out[8]= PrependTo[unsetVar, 1]
```

## Implementation notes

**Algorithm.** `builtin_prepend_to` shares `append_to_entry`/`append_to_impl` with `AppendTo`, with `prepend = true`. The same checks apply (`::rvalue`, `Set::wrsym`, `::normal`), a LinkedList grows at the front in place through `ds_append_to`, an association uses `assoc_add_rules` with prepend order, and every other value is rebuilt by `builtin_prepend` and assigned back with `inplace_assign_back` (with `pack_offer` for numeric lists).

**Data structures.** The variable's OwnValue; the new list is a fresh argument array whose elements are refcount-shared with the old one.

**Complexity / limits.** The in-place fast path is append-only, so a plain list costs O(n) per `PrependTo` and a loop of n prepends is O(n^2); a LinkedList is O(1).

- `HoldFirst`. The target may be a symbol or any assignable form with a value,
  such as `m[[1]]`, `f[1]`, `Options[f]`, or a `Module` local.
- The new value is `Append[x, elem]` / `Prepend[x, elem]`, so these accept every
  representation `Append` does. A packed array keeps its buffer
  (`a = Range[5]; AppendTo[a, 6]` leaves `a` packed), and an element whose
  type does not fit the buffer gives an ordinary List (`AppendTo[a, x]`).
  Before v0.522 any packed variable was silently left unchanged.
- An association appends by key; a non-rule element assigns the unevaluated
  `Append[assoc, elem]`, as in the reference.
- `X::rvalue` when the symbol has no value; `X::normal` when the value is an
  atom (`b = 5; AppendTo[b, 1]`). Both leave the call unevaluated.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [AppendTo](../../structural-manipulation/AppendTo/), [HoldFirst](../../expression-information/HoldFirst/), [Module](../../scoping-constructs/Module/), [Append](../../data-structures/Append/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)

## Notes & additional examples

### Notes

- `PrependTo[x, e]` is `x = Prepend[x, e]`, and returns the new value. `x` must be a variable with a value or a `Part` of one.
- A literal or a symbol without a value gives `PrependTo::rvalue`; a `Protected` variable gives `Set::wrsym`.
- Unlike `AppendTo`, a plain list is copied on every call, so a loop of n prepends is O(n^2); a LinkedList prepends in O(1).
- Attributes: `HoldFirst`, `Protected`.
