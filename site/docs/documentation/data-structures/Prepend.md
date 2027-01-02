# Prepend

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Prepend[expr, elem]`**

adds elem to the beginning of expr. On a LinkedList it gives a new LinkedList; PrependTo changes one in place.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= Append[<|"a" -> 1, "b" -> 2|>, "c" -> 3]
Out[1]= <|"a" -> 1, "b" -> 2, "c" -> 3|>

In[2]:= Append[<|"a" -> 1, "b" -> 2|>, "a" -> 9]
Out[2]= <|"b" -> 2, "a" -> 9|>

In[3]:= Prepend[<|"a" -> 1, "b" -> 2|>, "b" -> 9]
Out[3]= <|"b" -> 9, "a" -> 1|>
```

### Applications (11)

```mathematica
In[4]:= Prepend[{2, 3, 4}, 1]
Out[4]= {1, 2, 3, 4}
```

Works on any head, not just List

```mathematica
In[5]:= Prepend[f[b, c], a]
Out[5]= f[a, b, c]
```

A rule goes to the front of the association

```mathematica
In[6]:= Prepend[<|a -> 1, b -> 2|>, c -> 3]
Out[6]= <|c -> 3, a -> 1, b -> 2|>
```

```mathematica
In[7]:= Prepend[{}, x]
Out[7]= {x}
```

A new first row

```mathematica
In[8]:= Prepend[{{3, 4}, {5, 6}}, {1, 2}]
Out[8]= {{1, 2}, {3, 4}, {5, 6}}
```

The result is evaluated, so a sum is put in order

```mathematica
In[9]:= Prepend[a + b, c]
Out[9]= a + b + c
```

An existing key moves to the front with its new value

```mathematica
In[10]:= Prepend[<|a -> 1, b -> 2|>, b -> 5]
Out[10]= <|b -> 5, a -> 1|>
```

The operator form

```mathematica
In[11]:= Prepend[0][{1, 2}]
Out[11]= {0, 1, 2}
```

The variable does not change; PrependTo would change it

```mathematica
In[12]:= list = {2, 3}; Prepend[list, 1]; list
Out[12]= {2, 3}
```

Partial sums that start at 0

```mathematica
In[13]:= Prepend[Accumulate[{1, 2, 3, 4}], 0]
Out[13]= {0, 1, 3, 6, 10}
```

Builds the list in reverse

```mathematica
In[14]:= Fold[Prepend, {}, {a, b, c}]
Out[14]= {c, b, a}
```

## Implementation notes

**Algorithm.** `builtin_prepend` makes a new expression with the same head, the new element first and all old arguments after it. The result is evaluated, so a head such as `Plus` sorts its arguments again.

Other kinds of first argument have their own paths:

- An association: `assoc_add_rules` puts the rule, or the list of rules, at the front. An old entry with the same key is removed.
- A packed array or `NDArray`: `ndstruct_append` allocates one larger buffer and copies the element and the old data into it, if the element fits the type of the array. Otherwise the array is turned into a list first, so an exact integer in front of real numbers stays exact.
- An atom: the message `Prepend::normal`, and the call stays unevaluated.

A list whose elements are all numbers is offered for packing at the end (`append_offer_pack`).

**Data structures.** A new array of argument pointers; the elements are shared by reference count.

**Complexity / limits.** Linear in the length of the expression. Building a list by repeated `Prepend` is therefore quadratic; `Table`, `Sow` and `Reap`, or `Reverse` at the end are faster. `PrependTo` also stores the result in a variable. Attribute: `Protected`.

- As in the reference, an existing entry with the same key is **moved**: it is
  removed from its old position and the new value is placed at the end
  (`Append`) or the front (`Prepend`).
- A non-rule element leaves `Append`/`Prepend` unevaluated; `AppendTo[a, 5]`
  assigns the unevaluated `Append[a, 5]`, exactly like the reference.
- `O(n + m)`: membership is tested through an indexed association of the new
  rules.

**Attributes:** `Protected`.

## References

**See also:** [Append](../../data-structures/Append/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)

## Notes & additional examples

### Notes

`Prepend` adds the element at the front while keeping the original head, so it is not
restricted to lists. For an association the argument must be a rule (or rules); it is
placed first, and if its key already exists the old entry is dropped from its former
position. `Append` is the tail-side counterpart.
