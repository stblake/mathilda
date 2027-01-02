# MachineIntegerQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MachineIntegerQ[expr]`**

gives True if expr is a machine-word (64-bit) integer, False otherwise.

<details>
<summary>Notes</summary>

Unlike IntegerQ, returns False for a BigInt: MachineIntegerQ\[2^100\] is False because that value has been promoted out of a 64-bit word.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Fits in a 64-bit word

```mathematica
In[1]:= MachineIntegerQ[5]
Out[1]= True
```

The largest machine integer and the next one

```mathematica
In[2]:= MachineIntegerQ /@ {2^63 - 1, 2^63}
Out[2]= {True, False}
```

The lower limit

```mathematica
In[3]:= MachineIntegerQ /@ {-2^63, -2^63 - 1}
Out[3]= {True, False}
```

A large integer is an integer, but not a machine integer

```mathematica
In[4]:= {IntegerQ[2^100], MachineIntegerQ[2^100]}
Out[4]= {True, False}
```

A real number is not an integer

```mathematica
In[5]:= MachineIntegerQ[3.]
Out[5]= False
```

A result that fits is stored as a machine integer again

```mathematica
In[6]:= MachineIntegerQ[2^100 - 2^100 + 7]
Out[6]= True
```

The first factorial that needs more than 64 bits

```mathematica
In[7]:= NestWhile[# + 1 &, 1, MachineIntegerQ[#!] &]
Out[7]= 21
```

A symbol gives False

```mathematica
In[8]:= MachineIntegerQ[n]
Out[8]= False
```

## Implementation notes

**Algorithm.** `builtin_machineintegerq` returns `True` if its argument has the node type
`EXPR_INTEGER`, a signed 64-bit integer, and `False` for every other type. The value is not
examined. This is enough because integers have one representation each: arithmetic that
overflows produces an `EXPR_BIGINT` held by GMP, and `expr_bigint_normalize` turns a GMP
result that fits in 64 bits back into an `EXPR_INTEGER`.

**Complexity / limits.** Constant time. The limit is 64 bits on every platform, since the
payload is an `int64_t` and not a `long`. A call without exactly one argument stays
unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_bitwise.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bitwise.c)

## Notes & additional examples

### Notes

`MachineIntegerQ[expr]` gives `True` if `expr` is an integer between `-2^63` and `2^63 - 1`,
which Mathilda stores in one machine word. Larger integers are stored with GMP; arithmetic
switches between the two by itself, so results are always exact. The test is useful for
predicting speed, because packed integer lists hold only machine integers.
