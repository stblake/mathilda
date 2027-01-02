# KeyDropFrom

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KeyDropFrom[s, key]  |  KeyDropFrom[s, {keys}]`**

Removes the given keys from the association held by symbol s, modifying s in place, and returns the new association.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= as = <|"a" -> 1, "b" -> 2, "c" -> 3|>; KeyDropFrom[as, "b"]; as
Out[1]= <|"a" -> 1, "c" -> 3|>

In[2]:= as["a"] =.; as
Out[2]= <|"c" -> 3|>
```

### Applications (10)

```mathematica
In[3]:= stock = <|"apples" -> 3, "pears" -> 0, "plums" -> 7|>;
```

Gives the new association

```mathematica
In[4]:= KeyDropFrom[stock, "pears"]
Out[4]= <|"apples" -> 3, "plums" -> 7|>
```

The variable itself has changed

```mathematica
In[5]:= stock
Out[5]= <|"apples" -> 3, "plums" -> 7|>
```

Several keys at once

```mathematica
In[6]:= KeyDropFrom[stock, {"apples", "plums"}]
Out[6]= <||>
```

A key that is not there is ignored

```mathematica
In[7]:= a = <|1 -> x, 2 -> y|>; KeyDropFrom[a, 3]
Out[7]= <|1 -> x, 2 -> y|>
```

Another variable with the same value is not affected

```mathematica
In[8]:= b = a; KeyDropFrom[a, 1]; {a, b}
Out[8]= {<|2 -> y|>, <|1 -> x, 2 -> y|>}
```

KeyDrop only returns a result and leaves b alone

```mathematica
In[9]:= KeyDrop[b, 1]; b
Out[9]= <|1 -> x, 2 -> y|>
```

Another way to remove one key

```mathematica
In[10]:= b[2] =.; b
Out[10]= <|1 -> x|>
```

Keep the three newest entries

```mathematica
In[11]:= cache = <||>; Do[cache[n] = n^2; If[Length[cache] > 3, KeyDropFrom[cache, First[Keys[cache]]]], {n, 6}]; cache
Out[11]= <|4 -> 16, 5 -> 25, 6 -> 36|>
```

```mathematica
In[12]:= Attributes[KeyDropFrom]
Out[12]= {HoldFirst, Protected}
```

## Implementation notes

**Algorithm.** `builtin_key_drop_from` calls `assoc_drop_keys_from_symbol`. That checks that the first argument is a symbol with a value, and gives the message `rvalue` if it has none. It evaluates the symbol, makes sure the value is an association, and evaluates `KeyDrop[value, keys]`. The result is stored as the new value of the symbol and returned. Which keys match, and how a list of keys is read, is therefore decided by `KeyDrop`.

The same function is the engine of `s[key] =.` for a symbol that holds an association; `Unset` in `src/core.c` calls it.

**Data structures.** An association is an expression with a key index. The one in the variable is not edited in place: `KeyDrop` builds a new one from the entries that remain, in their old order, and the variable is pointed at it. Other variables that hold the old association keep it.

**Complexity / limits.** Time proportional to the length of the association for each call, whatever the number of keys. To remove many keys give them in one list rather than in a loop. Attributes: `HoldFirst`, `Protected`.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [KeyDrop](../../data-structures/KeyDrop/), [AssociateTo](../../data-structures/AssociateTo/), [Append](../../data-structures/Append/), [HoldFirst](../../expression-information/HoldFirst/), [Protected](../../expression-information/Protected/)

- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)

## Notes & additional examples

### Notes

- The first argument must be a symbol whose value is an association. It is held, so that the variable and not its value is changed.
- A variable without a value gives the message `KeyDropFrom::rvalue`. If the value is not an association the call stays unevaluated.
- A list as second argument is a list of keys. To remove a key that is itself a list, put it in another list.
- See also `KeyDrop`, `AssociateTo`, `KeyTake`, `Unset`.
