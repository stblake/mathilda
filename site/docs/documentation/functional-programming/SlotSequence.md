# SlotSequence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

## or SlotSequence\[n\] represents the sequence of arguments from the n-th onward (empty when none remain).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

All arguments are inserted as a sequence

```mathematica
In[1]:= f[##, x] &[a, b]
Out[1]= f[a, b, x]
```

All arguments from the second on

```mathematica
In[2]:= f[##2] &[a, b, c]
Out[2]= f[b, c]
```

A function with any number of arguments

```mathematica
In[3]:= {Length[{##}], Total[{##}]} &[5, 6, 7]
Out[3]= {3, 18}
```

Moving the first element to the end

```mathematica
In[4]:= Apply[{##2, #1} &, {1, 2, 3}]
Out[4]= {2, 3, 1}
```

The sequence can be empty

```mathematica
In[5]:= {f[##] &[], f[##3] &[a, b]}
Out[5]= {f[], f[]}
```

The function with the body ## returns an empty sequence, so nothing is inserted

```mathematica
In[6]:= Table[If[OddQ[i], i, ## &[]], {i, 6}]
Out[6]= {1, 3, 5}
```

Passing all arguments on

```mathematica
In[7]:= Sort[{3, 1, 2}, Greater[##] &]
Out[7]= {3, 2, 1}
```

The arguments are evaluated before they are inserted

```mathematica
In[8]:= Hold[##] &[1 + 1, 2]
Out[8]= Hold[2, 2]
```

A wrapper for a function with an unknown number of arguments

```mathematica
In[9]:= traced[g_] := Function[AppendTo[calls, {##}]; g[##]]; calls = {}; traced[Plus][1, 2, 3]; calls
Out[9]= {{1, 2, 3}}
```

```mathematica
In[10]:= FullForm[f[##] &]
Out[10]= Function[f[SlotSequence[1]]]

In[11]:= Attributes[SlotSequence]
Out[11]= {NHoldAll, Protected}
```

## Implementation notes

**What it is.** `SlotSequence[n]` is a placeholder. `##` is read as `SlotSequence[1]` and `##n` as `SlotSequence[n]`. On its own it stays unevaluated.

**What reads it.** `apply_pure_function` in `purefunc.c` calls `substitute_slots` on the body when a pure function is applied. The worker `slots_rec` replaces `SlotSequence[n]` by `Sequence[...]` with copies of the arguments from the n-th to the last. The evaluator then splices this sequence into the surrounding call, as it does for every `Sequence`. For n one larger than the number of arguments the sequence is empty and disappears.

The worker does not enter a nested `Function` that uses slots, and it does enter one with named parameters, just as for `Slot`.

**Limits.** A head with the attribute `SequenceHold` keeps the `Sequence` as a visible argument. Attributes: `NHoldAll`, `Protected`.

**Attributes:** `NHoldAll`, `Protected`.

## References

- Source: [`src/purefunc.c`](https://github.com/stblake/mathilda/blob/main/src/purefunc.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_purefunc.c`](https://github.com/stblake/mathilda/blob/main/tests/test_purefunc.c)

## Notes & additional examples

### Notes

- `##` is all the arguments of a pure function and `##n` all from the n-th on. They are put in place as a `Sequence`, so `{##}` is the list of arguments.
- `##n` is empty if there are exactly `n - 1` arguments.
- As with `#`, the sequence belongs to the innermost `&` around it.
- Attributes: `NHoldAll`, `Protected`.
