# Decrement

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Decrement[x]`**

or x-- decreases the value of x by 1, returning the old value of x.

<details>
<summary>Notes</summary>

Decrement has attribute HoldFirst. In Decrement\[x\], x can be a symbol or a Part expression referring to an existing value (e.g. list\[\[2\]\]--). If x has no assigned value, Decrement::rvalue is emitted and the expression is left unevaluated.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The value is the old one; the variable changes afterwards

```mathematica
In[1]:= k = 5; old = k--; {old, k}
Out[1]= {5, 4}
```

Each use sees the effect of the one before

```mathematica
In[2]:= k = 5; {k--, k--, k}
Out[2]= {5, 4, 3}
```

One part of a list

```mathematica
In[3]:= list = {10, 20, 30}; list[[2]]--; list
Out[3]= {10, 19, 30}
```

A whole list: the subtraction threads

```mathematica
In[4]:= list--; list
Out[4]= {9, 18, 29}
```

An indexed value

```mathematica
In[5]:= n["a"] = 3; n["a"]--; n["a"]
Out[5]= 2
```

One entry of an association

```mathematica
In[6]:= stock = <|"nut" -> 4, "bolt" -> 9|>; stock["nut"]--; stock
Out[6]= <|"nut" -> 3, "bolt" -> 9|>
```

The index is evaluated once, so i advances once

```mathematica
In[7]:= i = 1; v = {7, 7, 7}; v[[i++]]--; {i, v}
Out[7]= {2, {6, 7, 7}}
```

Symbolic values work the same way

```mathematica
In[8]:= p = 2 q; p--; p
Out[8]= -1 + 2 q
```

A symbol without a value gives Decrement::rvalue

```mathematica
In[9]:= Quiet[Check[nothing--, "no value to change"]]
Out[9]= "no value to change"
```

The test sees the old value and the body the new one

```mathematica
In[10]:= c = 3; steps = {}; While[c-- > 0, AppendTo[steps, c]]; steps
Out[10]= {2, 1, 0}
```

```mathematica
In[11]:= Attributes[Decrement]
Out[11]= {HoldFirst, Protected}
```

## Implementation notes

**Algorithm.** `builtin_decrement` calls the shared worker `increment_core` with the step 1, mode `IC_SUB` and `pre = false`. The worker

1. evaluates the indices of the target once (`lvalue_freeze_parts` for `Part`; the arguments of an indexed value `f[i]`), so that the read and the write address the same element;
2. evaluates the target to get the old value; a symbol without an OwnValue, or an indexed expression that evaluates to itself, gives `Decrement::rvalue` and stays unevaluated;
3. forms `Plus[old, Times[-1, 1]]` and evaluates it, so lists thread and symbolic values simplify;
4. writes the result back by evaluating `Set[target, new]`;
5. returns the old value, because `pre` is false.

A list target `{a, b}--` is treated as `{a, b} = {a, b} - 1`, without the check for a value. A `Throw` or `Abort` raised while an index or the old value is evaluated is returned, and nothing is assigned.

**Data structures.** A temporary copy of the target with its indices evaluated.

**Complexity / limits.** One read, one addition and one assignment. Attributes: `HoldFirst`, `Protected`.

**Attributes:** `HoldFirst`, `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_print.c`](https://github.com/stblake/mathilda/blob/main/tests/test_print.c)

## Notes & additional examples

### Notes

- `x--` subtracts 1 from `x` and gives the value `x` had before. `--x` (`PreDecrement`) gives the new value. Use `x -= d` (`SubtractFrom`) for a step other than 1.
- The argument must be something with a value that can be assigned: a symbol, a part `x[[i]]`, an indexed value `f[i]`, an entry of an association, or a list of these. Otherwise `Decrement::rvalue` is issued and the expression stays as it is.
- Attributes: `HoldFirst`, `Protected`.
