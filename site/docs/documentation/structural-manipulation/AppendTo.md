# AppendTo

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AppendTo[x, elem]`**

appends elem to the value of x and resets x to the result (x = Append\[x, elem\]).

<details>
<summary>Notes</summary>

On a LinkedList the list itself grows in place in O(1) and is returned; every variable holding it sees the change. A machine-number List result is packed. AppendTo::llcyc refuses an element that would make a LinkedList contain itself.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= m = Table[i + j, {i, 2}, {j, 2}]; AppendTo[m[[1]], 9]; m
Out[1]= {{2, 3, 9}, {3, 4}}
```

### Applications (8)

Set up a variable

```mathematica
In[2]:= v = {1, 2};
```

The new value is returned

```mathematica
In[3]:= AppendTo[v, 3]
Out[3]= {1, 2, 3}
```

And assigned back to the variable

```mathematica
In[4]:= v
Out[4]= {1, 2, 3}
```

A part of a variable can be extended

```mathematica
In[5]:= m = {{1, 2}, {3, 4}}; AppendTo[m[[2]], 5]; m
Out[5]= {{1, 2}, {3, 4, 5}}
```

Any head works

```mathematica
In[6]:= s = f[a]; AppendTo[s, b]; s
Out[6]= f[a, b]
```

An association appends a key

```mathematica
In[7]:= as = <|"a" -> 1|>; AppendTo[as, "b" -> 2]; as
Out[7]= <|"a" -> 1, "b" -> 2|>
```

An accumulator loop

```mathematica
In[8]:= w = {}; Do[AppendTo[w, i^2], {i, 5}]; w
Out[8]= {1, 4, 9, 16, 25}
```

A literal list is not a variable, so the call stays unevaluated

```mathematica
In[9]:= AppendTo[{1, 2}, 3]
Out[9]= AppendTo[{1, 2}, 3]
```

## Implementation notes

**Algorithm.** `builtin_append_to` enters `append_to_entry`, which for a `Part` target freezes the indices once with `lvalue_freeze_parts` and then calls `append_to_impl`. That checks the target (a non-symbol atom or a symbol without OwnValues gives `::rvalue`, a `Protected` variable `Set::wrsym`), evaluates the current value, and picks a path: a LinkedList grows in place via `ds_append_to`; a SparseArray goes through `Append`; an association appends by key (`assoc_try_inplace_update` or `assoc_add_rules`); a value owned only by the variable (`symtab_value_exclusively_owned`) grows in place, a packed buffer through `ndstruct_append_inplace`; otherwise `builtin_append` builds the new list, `pack_offer` repacks numeric accumulators, and `inplace_assign_back` stores it.

**Data structures.** The variable's OwnValue `Expr`; packed rank-1 buffers grow with capacity doubling; string lists `realloc` their argument array.

**Complexity / limits.** Amortised O(1) per call on an exclusively owned packed or string list, O(n) bandwidth-bound per call on the copying path, O(1) on a LinkedList.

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

**See also:** [PrependTo](../../structural-manipulation/PrependTo/), [HoldFirst](../../expression-information/HoldFirst/), [Module](../../scoping-constructs/Module/), [Append](../../data-structures/Append/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_abort_poison.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort_poison.c)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)

## Notes & additional examples

### Notes

- `AppendTo[x, e]` is `x = Append[x, e]`, and returns the new value. `x` must be a variable with a value or a `Part` of one; the `Part` indices are evaluated once.
- A literal or a symbol without a value gives `AppendTo::rvalue`; a `Protected` variable gives `Set::wrsym` before anything changes.
- A list owned only by the variable grows in place (a packed buffer doubles its capacity), so an accumulator loop is linear rather than quadratic; a LinkedList grows in O(1).
- Attributes: `HoldFirst`, `Protected`.
