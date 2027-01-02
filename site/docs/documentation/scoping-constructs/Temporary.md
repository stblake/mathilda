# Temporary

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Temporary`**

is an attribute of the local symbols that Module creates. Such a symbol is removed when nothing refers to it any more.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The local variables of a Module have this attribute

```mathematica
In[1]:= Module[{t}, Attributes[t]]
Out[1]= {Temporary}
```

After the Module the symbol is gone

```mathematica
In[2]:= Module[{t = 5}, t^2]; Names["t$*"]
Out[2]= {}
```

A variable that is still used by a function stays

```mathematica
In[3]:= counter = Module[{k = 0}, (++k) &]; {counter[], counter[], Length[Names["k$*"]]}
Out[3]= {1, 2, 1}
```

Symbols made by Unique have it as well

```mathematica
In[4]:= Attributes[Evaluate[Unique[]]]
Out[4]= {Temporary}
```

It can be set like other attributes

```mathematica
In[5]:= SetAttributes[s, Temporary]; Attributes[s]
Out[5]= {Temporary}
```

```mathematica
In[6]:= ClearAttributes[s, Temporary]; Attributes[s]
Out[6]= {}
```

## Implementation notes

**What it is.** The name of an attribute, stored as the bit `ATTR_TEMPORARY` in the attribute word of a symbol. The table in `attr.c` translates between the bit and the symbol `Temporary` for `Attributes`, `SetAttributes` and `ClearAttributes`.

**Who sets it.** `Module` in `modular.c` registers each of its variables with `symtab_temp_begin`, and `Unique` gives the bit to the symbols it creates.

**What reads it.** The symbol table. When a `Module` ends, `symtab_temp_release` tries to remove its variables (`temp_try_reclaim`). The number of references to the symbol is compared with the references from its own definitions. If there are no others, the definitions and the name are freed. If there are others, the symbol is kept, and a later pass (`temp_sweep_pass`) looks at it again.

**Without the bit.** The symbol stays until `Remove` is used.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/scoping-constructs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/scoping-constructs.md)

## Notes & additional examples

### Notes

- `Temporary` is an attribute. A symbol that has it is removed when nothing refers to it any more.
- `Module` and `Unique` give it to the symbols they create. That keeps the symbol table small in long computations.
- A local variable that is part of a result, or of a definition that still exists, stays in use and keeps its value.
- To keep such a symbol in any case, remove the attribute with `ClearAttributes`.
