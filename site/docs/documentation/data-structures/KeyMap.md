# KeyMap

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KeyMap[f, assoc]`**

Applies f to every key, keeping values (keys that collide collapse with last-value-wins).

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= KeyMap[f, <|1 -> 10, 2 -> 20|>]
Out[1]= <|f[1] -> 10, f[2] -> 20|>
```

### Applications (9)

Transform each key, values kept

```mathematica
In[2]:= KeyMap[f, <|a -> 1, b -> 2|>]
Out[2]= <|f[a] -> 1, f[b] -> 2|>
```

Distinct keys may collapse; last value wins

```mathematica
In[3]:= KeyMap[EvenQ, <|1 -> a, 2 -> b, 3 -> c, 4 -> d|>]
Out[3]= <|False -> c, True -> d|>
```

```mathematica
In[4]:= KeyMap[ToUpperCase, <|"ab" -> 1, "cd" -> 2|>]
Out[4]= <|"AB" -> 1, "CD" -> 2|>
```

Integer keys become strings

```mathematica
In[5]:= KeyMap[ToString, <|1 -> x, 2 -> y|>]
Out[5]= <|"1" -> x, "2" -> y|>
```

The operator form

```mathematica
In[6]:= KeyMap[f][<|a -> 1|>]
Out[6]= <|f[a] -> 1|>
```

Rename some keys

```mathematica
In[7]:= KeyMap[Replace[{"nm" -> "name", "yr" -> "year"}], <|"nm" -> "Ada", "yr" -> 1815, "id" -> 7|>]
Out[7]= <|"name" -> "Ada", "year" -> 1815, "id" -> 7|>
```

Keys can be any expression

```mathematica
In[8]:= KeyMap[Reverse, <|{1, 2} -> a, {3, 4} -> b|>]
Out[8]= <|{2, 1} -> a, {4, 3} -> b|>
```

Map changes the values instead

```mathematica
In[9]:= Map[f, <|a -> 1, b -> 2|>]
Out[9]= <|a -> f[1], b -> f[2]|>
```

```mathematica
In[10]:= KeyMap[f, <||>]
Out[10]= <||>
```

## Implementation notes

**Algorithm.** `builtin_keymap` applies `f` to each key (`apply1(f, key)`), keeps the
value unchanged, and rebuilds the association with `assoc_from_rules`. The
re-canonicalisation matters: `f` may map two distinct keys to the same new key, and
`assoc_from_rules` then applies the usual association rule — a later entry's value
wins for a collided key.

**Data structures.** A fresh `Rule[newkey, value]` array fed to `assoc_from_rules`,
which de-duplicates keys through its own hash index.

**Complexity / limits.** O(n), one `f` evaluation per key, plus the O(n) canonicalise.
Because keys can collide, the result may be shorter than the input. `KeyValueMap`
instead feeds both key and value to `f` and returns a plain `List`.

**Attributes:** `Protected`.

## References

**See also:** [RuleDelayed](../../assignment-and-rules/RuleDelayed/)

- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)

## Notes & additional examples

### Notes

Only the keys are transformed; the values ride along. If `f` sends two keys to the
same result the association re-canonicalises and the later entry's value survives, so
the output can be shorter than the input (as in the `EvenQ` example, where four keys
collapse to `False` and `True`).
