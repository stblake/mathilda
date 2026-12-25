# KeyDropFrom

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KeyDropFrom[s, key]  |  KeyDropFrom[s, {keys}]`**

Removes the given keys from the association held by symbol s, modifying s in place, and returns the new association.

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= as = <|"a" -> 1, "b" -> 2, "c" -> 3|>; KeyDropFrom[as, "b"]; as
Out[1]= <|"a" -> 1, "c" -> 3|>

In[2]:= as["a"] =.; as
Out[2]= <|"c" -> 3|>
```

## Implementation notes

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [KeyDrop](../../data-structures/KeyDrop/), [AssociateTo](../../data-structures/AssociateTo/), [Append](../../data-structures/Append/), [HoldFirst](../../other-advanced/HoldFirst/)

- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
