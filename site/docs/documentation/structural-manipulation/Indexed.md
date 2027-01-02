# Indexed

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Indexed[expr, i]`**

or Indexed\[expr, {i, j, ...}\] represents the component of expr with

<details>
<summary>Notes</summary>

indices i, j, ...; it stays symbolic until expr is a List, and then gives that part.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

A list gives its part

```mathematica
In[1]:= Indexed[{a, b, c}, 2]
Out[1]= b
```

```mathematica
In[2]:= Indexed[{{a, b}, {c, d}}, {2, 1}]
Out[2]= c
```

Anything else stays symbolic; a single index becomes a list

```mathematica
In[3]:= Indexed[x, 1]
Out[3]= Indexed[x, {1}]
```

Components turn into numbers when v gets a value

```mathematica
In[4]:= Table[Indexed[v, i], {i, 3}] /. v -> {10, 20, 30}
Out[4]= {10, 20, 30}
```

```mathematica
In[5]:= Sum[Indexed[x, i]^2, {i, 3}]
Out[5]= Indexed[x, {1}]^2 + Indexed[x, {2}]^2 + Indexed[x, {3}]^2
```

A component can be a variable of differentiation

```mathematica
In[6]:= D[Sum[Indexed[x, i]^2, {i, 3}], Indexed[x, 2]]
Out[6]= 2 Indexed[x, {2}]
```

Or an unknown

```mathematica
In[7]:= Solve[Indexed[x, 1] + 2 == 5, Indexed[x, 1]]
Out[7]= {{Indexed[x, {1}] -> 3}}
```

Counting from the end

```mathematica
In[8]:= Indexed[{a, b, c}, -1]
Out[8]= c
```

Goes as far as the indices are integers

```mathematica
In[9]:= Indexed[{{a, b}, {c, d}}, {2, j}]
Out[9]= Indexed[{c, d}, {j}]
```

```mathematica
In[10]:= Indexed[x, {i, j}] /. {x -> {{1, 2}, {3, 4}}, i -> 1, j -> 2}
Out[10]= 2
```

Typeset as a subscript

```mathematica
In[11]:= TeXForm[Indexed[x, {1, 2}]]
Out[11]= x_{1\, 2}
```

The index stays an integer

```mathematica
In[12]:= N[Indexed[x, 2]]
Out[12]= Indexed[x, {2}]
```

## Algorithm

indexed.c -- Indexed[expr, {i, j, ...}], an indexed object.

```text
Indexed[x, {i, j}] stands for the component x_(i,j) of x.  It stays symbolic
```

while x is not a List, so it can be differentiated, solved for and replaced like a variable (D[Indexed[x, 1]^2, Indexed[x, 1]] is 2 Indexed[x, {1}]); once x is a List it becomes the part (Indexed[x, {2}] /. x -> {a, b} is b).

Evaluation, as measured against the reference:

```text
  Indexed[expr, i]          a single index is the list {i}
  Indexed[expr, {}]         expr
  Indexed[list, {i, ...}]   takes Part one integer index at a time while the
                            value is a List (packed or not); the first index
                            that is not an integer (a symbol, All) ends the
                            walk and the rest stays indexed:
                            Indexed[{{a, b}, {c, d}}, {1, All}] is
                            Indexed[{a, b}, {All}]
  a zero / non-integer numeric index emits Indexed::ind, an index past the
  end Indexed::partw; the call then stays as entered.
```

An Association (atomic in the reference) is left alone.

```text
Attributes NHoldRest | Protected: N does not touch the indices.  Purely
```

structural, so the packed/NDArray kernel and Compile[] surfaces do not apply; a packed List is indexed straight off its buffer (ndarray_part).

## Implementation notes

**Algorithm.** `builtin_indexed` turns a single index into a list of one, and then walks along the indices. While the current value is a list and the next index is an integer, `indexed_part` replaces the value by that element; negative integers count from the end. The walk ends in one of three ways:

- all indices are used: the element reached is the result;
- the value is no longer a list, or the next index is a symbol: the result is `Indexed[value, {remaining indices}]`;
- an index does not exist: at the first step a message is given and the call stays as it is; at a later step the remaining indices are kept, and the message comes from evaluating that shorter object.

An empty list of indices gives the expression itself.

**Data structures.** Ordinary expressions. A packed list is read directly from its buffer by `ndarray_part`, without being unpacked.

**Complexity / limits.** One step for each index; the elements that are not selected are not copied. Calculus and equation solving need no special support, since an unevaluated `Indexed[x, {1}]` is treated there like any other atom-like variable. Attributes: `NHoldRest`, which keeps `N` away from the indices, and `Protected`.

**Attributes:** `NHoldRest`, `Protected`.

## References

**See also:** [TeXForm](../../expression-information/TeXForm/), [Protected](../../expression-information/Protected/), [ReadProtected](../../expression-information/ReadProtected/), [Compile](../../control-flow/Compile/)

- Source: [`src/indexed.c`](https://github.com/stblake/mathilda/blob/main/src/indexed.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_part.c`](https://github.com/stblake/mathilda/blob/main/tests/test_part.c)

## Notes & additional examples

### Notes

- `Indexed[x, i]` stands for the component `i` of `x` while `x` is still a symbol. `Part` is not suited to that: `x[[1]]` of a symbol is an error.
- An index past the end gives `Indexed::partw`, and 0 or a non-integer number gives `Indexed::ind`. The call then stays unevaluated.
- An association is not indexed.
- See also `Part`, `Subscript`, `Array`.
