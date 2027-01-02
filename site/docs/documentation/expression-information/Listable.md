# Listable

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Listable`**

is an attribute that makes a function apply to each element of a list: f\[{a, b}\] becomes {f\[a\], f\[b\]}.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The function is applied to each element

```mathematica
In[1]:= SetAttributes[f, Listable]; f[{a, b, c}]
Out[1]= {f[a], f[b], f[c]}
```

Other arguments are repeated

```mathematica
In[2]:= f[{a, b}, x]
Out[2]= {f[a, x], f[b, x]}
```

Lists of equal length are paired

```mathematica
In[3]:= f[{a, b}, {x, y}]
Out[3]= {f[a, x], f[b, y]}
```

Nested lists are followed to the bottom

```mathematica
In[4]:= f[{{a, b}, {c}}]
Out[4]= {{f[a], f[b]}, {f[c]}}
```

Arithmetic and elementary functions have the attribute

```mathematica
In[5]:= Sqrt[{1, 4, 9}] + {10, 20, 30}
Out[5]= {11, 22, 33}
```

A test written for one number

```mathematica
In[6]:= step[x_] := If[x > 0, 1, 0]; SetAttributes[step, Listable]; step[{-1, 2, 3}]
Out[6]= {0, 1, 1}
```

## Implementation notes

**What it is.** An attribute name that `string_to_attribute` in `src/attr.c` maps to the flag
`ATTR_LISTABLE`.

**Where it is read.** In `evaluate_step_core` in `src/eval.c`. After the arguments are evaluated,
`listable_arg_kinds` classifies them in one pass: lists, associations, `SparseArray` and
`LinkedList` objects. Lists are threaded element by element. Associations are
handled by `assoc_thread_listable`, and a `LinkedList` by `ll_thread_listable`.

**Numeric arrays.** If the argument is a packed list and the function has a kernel for numeric
arrays, as `Sin` and `Plus` have, the kernel computes the whole array at once and no threading
takes place. The result is the same.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`Listable` is an attribute. When a function that has it is called with one or more lists, the
evaluator replaces the call by a list of calls, before any definition of the function is used.
Lists of different lengths give the message `Thread::tdlen` and the call stays as it is. The
values of an association are threaded over in the same way.

Without the attribute, `Map`, `MapThread` and `Thread` do the same for a single call.
