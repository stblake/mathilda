# PreIncrement

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PreIncrement[x]`**

or ++x increases the value of x by 1, returning the new value of x. ++x is equivalent to x = x + 1.

<details>
<summary>Notes</summary>

PreIncrement has attribute HoldFirst. In PreIncrement\[x\], x can be a symbol or a Part expression referring to an existing value. If x has no assigned value, PreIncrement::rvalue is emitted and the expression is left unevaluated.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The value is the new one

```mathematica
In[1]:= j = 5; new = ++j; {new, j}
Out[1]= {6, 6}
```

The postfix form j++ gives the value before the change

```mathematica
In[2]:= j = 0; {++j, ++j, j++, j}
Out[2]= {1, 2, 2, 3}
```

One part of a list

```mathematica
In[3]:= list = {1, 2}; {++list[[1]], list}
Out[3]= {2, {2, 2}}
```

A whole list: the addition threads

```mathematica
In[4]:= ++list
Out[4]= {3, 3}
```

An indexed value

```mathematica
In[5]:= n["x"] = 41; ++n["x"]
Out[5]= 42
```

Symbolic values work the same way

```mathematica
In[6]:= p = 2 a; ++p
Out[6]= 1 + 2 a
```

The test sees the new value, so the loop stops at 5

```mathematica
In[7]:= c = 0; While[++c < 5]; c
Out[7]= 5
```

With the postfix form it goes one further

```mathematica
In[8]:= c = 0; While[c++ < 5]; c
Out[8]= 6
```

A counter with private state

```mathematica
In[9]:= counter = Module[{k = 0}, (++k) &]; {counter[], counter[], counter[]}
Out[9]= {1, 2, 3}
```

A symbol without a value gives PreIncrement::rvalue

```mathematica
In[10]:= Quiet[Check[++nothing, "no value to change"]]
Out[10]= "no value to change"
```

```mathematica
In[11]:= Attributes[PreIncrement]
Out[11]= {HoldFirst, Protected}
```

## Implementation notes

**Algorithm.** `builtin_preincrement` calls the shared worker `increment_core` with the step 1, mode `IC_ADD` and `pre = true`. The worker evaluates the indices of the target once, evaluates the target to get the old value, evaluates `Plus[old, 1]`, and writes the result back by evaluating `Set[target, new]`. Because `pre` is true it returns the new value; that flag is the only difference from `Increment`. A symbol without an OwnValue, or an indexed expression that evaluates to itself, gives `PreIncrement::rvalue`, and the call stays unevaluated.

**Data structures.** A temporary copy of the target with its indices evaluated, so that the read and the write address the same element.

**Complexity / limits.** One read, one addition and one assignment; for a list value the addition is linear in its length. Attributes: `HoldFirst`, `Protected`.

**Attributes:** `HoldFirst`, `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

- `++x` adds 1 to `x` and gives the new value; it does the same as `x = x + 1`. `x++` (`Increment`) gives the old value.
- The argument must be something with a value that can be assigned: a symbol, a part `x[[i]]`, an indexed value `f[i]`, an entry of an association, or a list of these. Otherwise `PreIncrement::rvalue` is issued and the expression stays as it is.
- Attributes: `HoldFirst`, `Protected`.
