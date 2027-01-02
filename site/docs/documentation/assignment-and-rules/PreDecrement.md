# PreDecrement

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PreDecrement[x]`**

or --x decreases the value of x by 1, returning the new value of x. --x is equivalent to x = x - 1.

<details>
<summary>Notes</summary>

PreDecrement has attribute HoldFirst. In PreDecrement\[x\], x can be a symbol or a Part expression referring to an existing value. If x has no assigned value, PreDecrement::rvalue is emitted and the expression is left unevaluated.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The value is the new one

```mathematica
In[1]:= m = 5; new = --m; {new, m}
Out[1]= {4, 4}
```

Compare the postfix form, which gives the value before the change

```mathematica
In[2]:= m = 5; {--m, m--, m}
Out[2]= {4, 4, 3}
```

One part of a list

```mathematica
In[3]:= list = {10, 20, 30}; {--list[[1]], list}
Out[3]= {9, {9, 20, 30}}
```

A whole list: the subtraction threads

```mathematica
In[4]:= --list
Out[4]= {8, 19, 29}
```

An indexed value

```mathematica
In[5]:= n[1] = 8; --n[1]; n[1]
Out[5]= 7
```

```mathematica
In[6]:= t = 1.5; --t
Out[6]= 0.5
```

Symbolic values work the same way

```mathematica
In[7]:= p = q^2; --p
Out[7]= -1 + q^2
```

The test already sees the new value

```mathematica
In[8]:= c = 4; steps = {}; While[--c > 0, AppendTo[steps, c]]; steps
Out[8]= {3, 2, 1}
```

A symbol without a value gives PreDecrement::rvalue

```mathematica
In[9]:= Quiet[Check[--nothing, "no value to change"]]
Out[9]= "no value to change"
```

```mathematica
In[10]:= FullForm[Hold[--x]]
Out[10]= Hold[PreDecrement[x]]

In[11]:= Attributes[PreDecrement]
Out[11]= {HoldFirst, Protected}
```

## Implementation notes

**Algorithm.** `builtin_predecrement` calls the shared worker `increment_core` with the step 1, mode `IC_SUB` and `pre = true`. The worker evaluates the indices of the target once, evaluates the target to get the old value, evaluates `Plus[old, Times[-1, 1]]`, and writes the result back by evaluating `Set[target, new]`. Because `pre` is true it returns the new value; that flag is the only difference from `Decrement`. A symbol without an OwnValue, or an indexed expression that evaluates to itself, gives `PreDecrement::rvalue`, and the call stays unevaluated. A `Throw` or `Abort` raised while the indices or the old value are evaluated is passed on before anything is assigned.

**Data structures.** A temporary copy of the target with its indices evaluated, so that the read and the write address the same element.

**Complexity / limits.** One read, one addition and one assignment; for a list value the addition is linear in its length. Attributes: `HoldFirst`, `Protected`.

**Attributes:** `HoldFirst`, `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)

## Notes & additional examples

### Notes

- `--x` subtracts 1 from `x` and gives the new value; it does the same as `x = x - 1`. `x--` (`Decrement`) gives the old value.
- The argument must be something with a value that can be assigned: a symbol, a part `x[[i]]`, an indexed value `f[i]`, an entry of an association, or a list of these. Otherwise `PreDecrement::rvalue` is issued and the expression stays as it is.
- Attributes: `HoldFirst`, `Protected`.
