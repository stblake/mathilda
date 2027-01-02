# Increment

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Increment[x]`**

or x++ increases the value of x by 1, returning the old value of x.

<details>
<summary>Notes</summary>

Increment has attribute HoldFirst. In Increment\[x\], x can be a symbol or a Part expression referring to an existing value (e.g. list\[\[2\]\]++). Increment threads over list values because Plus is Listable. If x has no assigned value, Increment::rvalue is emitted and the expression is left unevaluated.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The value is the old one; the variable changes afterwards

```mathematica
In[1]:= i = 5; old = i++; {old, i}
Out[1]= {5, 6}
```

Each use sees the effect of the one before

```mathematica
In[2]:= i = 1; {i++, i++, i}
Out[2]= {1, 2, 3}
```

One part of a list

```mathematica
In[3]:= list = {10, 20, 30}; list[[3]]++; list
Out[3]= {10, 20, 31}
```

A whole list: the addition threads

```mathematica
In[4]:= list++; list
Out[4]= {11, 21, 32}
```

The index is evaluated once, so i advances once

```mathematica
In[5]:= i = 1; v = {7, 7, 7}; v[[i++]]++; {i, v}
Out[5]= {2, {8, 7, 7}}
```

Counting letters

```mathematica
In[6]:= count = <||>; Do[count[c] = Lookup[count, c, 0]; count[c]++, {c, Characters["banana"]}]; count
Out[6]= <|"b" -> 1, "a" -> 3, "n" -> 2|>
```

Several variables at once

```mathematica
In[7]:= {a, b} = {1, 2}; {a, b}++; {a, b}
Out[7]= {2, 3}
```

Exact values stay exact

```mathematica
In[8]:= r = 1/2; r++; r
Out[8]= 3/2
```

A symbol without a value gives Increment::rvalue

```mathematica
In[9]:= Quiet[Check[nothing++, "no value to change"]]
Out[9]= "no value to change"
```

The usual step of a For loop

```mathematica
In[10]:= For[j = 0; s = 0, j < 5, j++, s += j^2]; {s, j}
Out[10]= {30, 5}
```

```mathematica
In[11]:= Attributes[Increment]
Out[11]= {HoldFirst, Protected}
```

## Implementation notes

**Algorithm.** `builtin_increment` calls the shared worker `increment_core` with the step 1, mode `IC_ADD` and `pre = false`. The worker

1. evaluates the indices of the target once (`lvalue_freeze_parts` for `Part`; the arguments of an indexed value `f[i]`), so that the read and the write address the same element;
2. evaluates the target to get the old value; a symbol without an OwnValue, or an indexed expression that evaluates to itself, gives `Increment::rvalue` and stays unevaluated;
3. forms `Plus[old, 1]` and evaluates it, so lists thread and symbolic values simplify;
4. writes the result back by evaluating `Set[target, new]`;
5. returns the old value, because `pre` is false.

A list target `{a, b}++` is treated as `{a, b} = {a, b} + 1`. The same worker serves `Decrement`, `PreIncrement`, `PreDecrement`, `AddTo`, `SubtractFrom`, `TimesBy` and `DivideBy`; they differ in the mode, the step and the `pre` flag.

**Data structures.** A temporary copy of the target with its indices evaluated.

**Complexity / limits.** One read, one addition and one assignment. Attributes: `HoldFirst`, `Protected`.

**Attributes:** `HoldFirst`, `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_increment.c`](https://github.com/stblake/mathilda/blob/main/tests/test_increment.c)

## Notes & additional examples

### Notes

- `x++` adds 1 to `x` and gives the value `x` had before. `++x` (`PreIncrement`) gives the new value. Use `x += d` (`AddTo`) for a step other than 1.
- The argument must be something with a value that can be assigned: a symbol, a part `x[[i]]`, an indexed value `f[i]`, an entry of an association, or a list of these. Otherwise `Increment::rvalue` is issued and the expression stays as it is.
- Attributes: `HoldFirst`, `Protected`.
