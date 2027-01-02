# StringLength

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StringLength["string"]`**

Gives the number of characters in a string.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= StringLength["tiger"]
Out[1]= 5

In[2]:= StringLength[""]
Out[2]= 0

In[3]:= StringLength["hello world"]
Out[3]= 11

In[4]:= StringLength[x]
Out[4]= StringLength[x]
```

### Applications (10)

The number of characters

```mathematica
In[5]:= StringLength["hello"]
Out[5]= 5
```

An empty string

```mathematica
In[6]:= StringLength[""]
Out[6]= 0
```

Threads over lists

```mathematica
In[7]:= StringLength[{"one", "three", "seven"}]
Out[7]= {3, 5, 5}
```

Spaces and the newline count

```mathematica
In[8]:= StringLength["a b\n"]
Out[8]= 4
```

Characters are counted, not bytes

```mathematica
In[9]:= StringLength["caf\:00e9"]
Out[9]= 4
```

The number of digits of 100!

```mathematica
In[10]:= StringLength[ToString[100!]]
Out[10]= 158
```

```mathematica
In[11]:= StringLength["Mathilda"] === Length[Characters["Mathilda"]]
Out[11]= True
```

The longest word

```mathematica
In[12]:= MaximalBy[StringSplit["a quick brown elephant"], StringLength]
Out[12]= {"elephant"}
```

Check that a column has one width

```mathematica
In[13]:= StringPadLeft[ToString[#], 5] & /@ {1, 22, 333} // StringLength
Out[13]= {5, 5, 5}
```

A number is not a string; the call stays as it is, use ToString first

```mathematica
In[14]:= Quiet[StringLength[42]]
Out[14]= StringLength[42]
```

## Implementation notes

**Algorithm.** `builtin_stringlength` passes the text, held as UTF-8, to `u8_length`
(`src/strings/utf8.c`), which counts code points. The loop loads eight bytes at a time and tests
the top bit of each with one mask. A block without such a bit is ASCII, and eight characters are
counted at once. At any other byte `u8_char_len` works out how many bytes belong to the
character, two to four for a valid sequence. A byte that starts no valid sequence counts as one
character, so the function gives an answer for damaged text as well.

**Data structures.** None; the string is read in place.

**Complexity / limits.** Linear in the number of bytes, since the length is not stored with the
string. The result is a machine integer. An argument that is not a string gives
`StringLength::string`, and the call stays unevaluated. Attributes `Listable` and `Protected`; the
evaluator threads it over lists before the function is called.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/)

- Source: [`src/strings/stringlength.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringlength.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)

## Notes & additional examples

### Notes

`StringLength["string"]` counts characters, one for each Unicode code point. A letter written as a
base letter followed by a combining accent therefore counts as two. A special character entered by
name, such as `\[Alpha]`, is one character.

An argument that is not a string gives the message `StringLength::string`. For the number of bytes
in a file use `FileSize`.
