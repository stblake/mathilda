# InfixNotation

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InfixNotation[token, head]`**

reads a named infix character as head\[a,b\] and prints it between a and b.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Display a function of two arguments with an operator

```mathematica
In[1]:= InfixNotation["⊕", xor]; xor[a, b]
Out[1]= a ⊕ b
```

The operator is read as the function

```mathematica
In[2]:= FullForm[a ⊕ b]
Out[2]= xor[a, b]
```

With a definition it computes

```mathematica
In[3]:= xor[a_Integer, b_Integer] := BitXor[a, b]; 12 ⊕ 10
Out[3]= 6
```

Repeated use is grouped from the left

```mathematica
In[4]:= FullForm[p ⊕ q ⊕ r]
Out[4]= xor[xor[p, q], r]
```

A product that distributes over sums

```mathematica
In[5]:= InfixNotation["⊗", tensor]; tensor[a_, b_ + c_] := tensor[a, b] + tensor[a, c]; tensor[u, v + w]
Out[5]= u ⊗ v + u ⊗ w
```

Typed with the operator

```mathematica
In[6]:= (u + v) ⊗ (x + y)
Out[6]= (u + v) ⊗ x + (u + v) ⊗ y
```

It binds more tightly than the sum

```mathematica
In[7]:= 2 + u ⊗ v
Out[7]= 2 + u ⊗ v
```

Only calls with two arguments are displayed with the operator

```mathematica
In[8]:= xor[a, b, c]
Out[8]= xor[a, b, c]
```

Ordinary operators cannot be redefined: a message and $Failed

```mathematica
In[9]:= InfixNotation["+", plus]
Out[9]= $Failed
```

## Implementation notes

**Algorithm.** `change_notation` passes the two arguments to `compile_infix`, which asks `notation_operator` in `src/parse.c` for the builtin head and the
precedence of the token. Only tokens of the class `OP_NAMED_INFIX` qualify, so `+`, `*` or `.` are rejected with
`InfixNotation::syntax`. The new rule, of kind `NOTATION_INFIX`, is added to the list `notation_rules`, unless the token or the head
already has one.

**Reading.** The parser recognises the operator as before and then calls `notation_infix`, which replaces the builtin head by the declared one while typed
input is read.

**Writing.** `notation_writer` finds the rule for a call with two arguments, and the printers write the token between them, with parentheses
according to the precedence.

**Complexity / limits.** A lookup is linear in the number of declarations. The associativity of the operator cannot be changed. Attributes:
`HoldAllComplete`, `Protected`.

**Attributes:** `HoldAllComplete`, `Protected`.

## References

- Source: [`src/notation.c`](https://github.com/stblake/mathilda/blob/main/src/notation.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`InfixNotation["op", f]` makes `a op b` stand for `f[a, b]` in input and output. The operator must be one of the infix characters that Mathilda already knows
without a fixed meaning, such as `⊕`, `⊗`, `⊙` or `∘`. Its precedence and grouping stay the same. Without a declaration, `a ⊕ b` is
`CirclePlus[a, b]`.

One operator can stand for one function at a time; a second declaration gives `InfixNotation::conflict`. The declaration lasts for the session, or until the end of a
`Block` in which it was made. `RemoveInfixNotation` removes it. For other forms, such as brackets, use `Notation`.
