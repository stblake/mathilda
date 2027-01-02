# RemoveInfixNotation

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RemoveInfixNotation[token, head]`**

restores the original named infix character.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

An operator for a function

```mathematica
In[1]:= InfixNotation["⊕", xor]; xor[a, b]
Out[1]= a ⊕ b
```

The function is displayed in the ordinary way again

```mathematica
In[2]:= RemoveInfixNotation["⊕", xor]; xor[a, b]
Out[2]= xor[a, b]
```

The operator has its original head again

```mathematica
In[3]:= FullForm[a ⊕ b]
Out[3]= CirclePlus[a, b]
```

It is free for another function

```mathematica
In[4]:= InfixNotation["⊕", directSum]; directSum[U, V]
Out[4]= U ⊕ V
```

This pair is not declared: a message and $Failed

```mathematica
In[5]:= RemoveInfixNotation["⊕", xor]
Out[5]= $Failed
```

So the declaration is still in force

```mathematica
In[6]:= directSum[U, V]
Out[6]= U ⊕ V
```

Removed

```mathematica
In[7]:= RemoveInfixNotation["⊕", directSum]; {directSum[U, V], directSum[V, U]}
Out[7]= {directSum[U, V], directSum[V, U]}
```

Definitions of the function are kept

```mathematica
In[8]:= InfixNotation["⊗", t]; t[1, x_] := x; RemoveInfixNotation["⊗", t]; t[1, 5]
Out[8]= 5
```

## Implementation notes

**Algorithm.** `change_notation` in `src/notation.c` recognises the call by its name. `compile_infix` checks that the token is a named infix character and
builds the rule that the declaration would have made. Every entry of the list `notation_rules` with the same token and the same head is then removed;
an infix rule always covers reading and writing, so both end together.

The evaluation clock is advanced after a change, so that results cached with the old notation are not reused. If no entry
matches, the function emits `RemoveInfixNotation::notdef` and returns `$Failed`.

**Data structures.** The linked list `notation_rules`, shared with `Notation`. The builtin operator table of the parser is never modified, which is why the original meaning is
there again at once.

**Complexity / limits.** Linear in the number of declarations. Attributes: `HoldAllComplete`, `Protected`.

**Attributes:** `HoldAllComplete`, `Protected`.

## References

- Source: [`src/notation.c`](https://github.com/stblake/mathilda/blob/main/src/notation.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`RemoveInfixNotation["op", f]` undoes `InfixNotation["op", f]`. Both the operator and the function must be given, and they must match the declaration.
Afterwards the operator stands for its builtin head, such as `CirclePlus` for `⊕`. If there is no such declaration, the message
`RemoveInfixNotation::notdef` is given and the result is `$Failed`.

A declaration made inside `Block` ends with the block and need not be removed.
