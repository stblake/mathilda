# Identity

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Identity[expr]`**

gives expr unchanged (the identity function).

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Identity[x]
Out[1]= x

In[2]:= Identity[1 + 2]
Out[2]= 3

In[3]:= Map[Identity, {a, b, c}]
Out[3]= {a, b, c}
```

### Applications (9)

Returns its argument

```mathematica
In[4]:= Identity[x]
Out[4]= x
```

The argument is evaluated as usual

```mathematica
In[5]:= Identity[1 + 1]
Out[5]= 2
```

The list is unchanged

```mathematica
In[6]:= Map[Identity, {1, 2, 3}]
Out[6]= {1, 2, 3}
```

Group equal elements

```mathematica
In[7]:= GroupBy[{1, 2, 1, 3, 2, 1}, Identity]
Out[7]= <|1 -> {1, 1, 1}, 2 -> {2, 2}, 3 -> {3}|>
```

The neutral element of composition

```mathematica
In[8]:= Composition[f, Identity]
Out[8]= f
```

The composition of no functions

```mathematica
In[9]:= Composition @@ {}
Out[9]= Identity
```

It is its own inverse

```mathematica
In[10]:= InverseFunction[Identity]
Out[10]= Identity
```

A default for an optional function argument

```mathematica
In[11]:= scale[v_, f_: Identity] := f /@ v; {scale[{1, 4}], scale[{1, 4}, Sqrt]}
Out[11]= {{1, 4}, {1, 2}}
```

A step in a list of functions that does nothing

```mathematica
In[12]:= Fold[#2[#1] &, 16, {Sqrt, Identity, Log2}]
Out[12]= 2
```

## Implementation notes

**Algorithm.** `builtin_identity` returns a reference to its single argument, which the evaluator has already
evaluated. With zero or several arguments it returns nothing, and the call stays unevaluated.

**Special treatment.** Other functions recognise the symbol `Identity`. `composition_simplify` in `src/core.c` removes it
from `Composition` and `RightComposition` and returns it for an empty composition.
`builtin_inverse_function` gives `Identity` as its own inverse.

**Complexity / limits.** Constant time; the argument is shared by reference count and not copied. The function is not
`Listable` and has no hold attribute. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_iter.c`](https://github.com/stblake/mathilda/blob/main/tests/test_iter.c)
- Tests: [`tests/test_repl_hooks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repl_hooks.c)
- Tests: [`tests/test_sequence.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sequence.c)

## Notes & additional examples

### Notes

`Identity[expr]` gives the value of `expr`. Use it where a function is required but nothing should be
done. It is equivalent to the pure function `# &` for one argument. It does not hold its argument, and with
any number of arguments other than one it stays unevaluated.
