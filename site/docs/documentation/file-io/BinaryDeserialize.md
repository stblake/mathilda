# BinaryDeserialize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BinaryDeserialize[bytes]`**

gives the expression stored in a ByteArray made by BinarySerialize.

**`BinaryDeserialize[bytes, h]`**

wraps h around the expression before it is evaluated.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= BinaryDeserialize[BinarySerialize[Unevaluated[1 + 1]], Hold]
Out[1]= Hold[1 + 1]
```

### Applications (6)

```mathematica
In[2]:= BinaryDeserialize[BinarySerialize[{a + b, 2.5, "text"}]]
Out[2]= {a + b, 2.5, "text"}
```

The result is evaluated, like any other

```mathematica
In[3]:= b = BinarySerialize[Unevaluated[1 + 1]]; BinaryDeserialize[b]
Out[3]= 2
```

Unless a head is wrapped around it first

```mathematica
In[4]:= BinaryDeserialize[b, Hold]
Out[4]= Hold[1 + 1]
```

Compiled again on reading

```mathematica
In[5]:= BinaryDeserialize[BinarySerialize[Compile[{{t, _Real}}, t^2 + 1]]][1.5]
Out[5]= 3.25
```

Bytes that are not in the format

```mathematica
In[6]:= Quiet[BinaryDeserialize[ByteArray[{1, 2, 3}]]]
Out[6]= $Failed
```

A byte is missing at the end

```mathematica
In[7]:= Quiet[BinaryDeserialize[ByteArray[Drop[First[b], -1]]]]
Out[7]= $Failed
```

## Implementation notes

**Algorithm.** `mx_decode` checks the header, loads the symbol table and the node stream, and runs the stream as a small stack program: each opcode builds one node, taking its parts from the stack. There is no recursion, so depth is limited by memory only. Every symbol name is looked up once per file. A large array is read straight into the buffer that will own it.

The input is treated as hostile. The checksums find accidents, but anyone can compute one, so every length is compared with the bytes that remain before memory is allocated, every index with its table, and every payload that other code indexes by is validated: array shapes, truth values, finiteness in a packed list, and the row pointers and column order of a `SparseArray`. An opcode or code the reader does not know is an error, never skipped. The test suite reads about 120,000 damaged inputs with their checksums recomputed.

**Data structures.** A value stack, the table of symbol nodes, and the table of shared nodes, one reference to each. Hashes, evaluation stamps and an Association's index are not stored and are rebuilt when first needed.

**Complexity / limits.** Linear in the input. Most of the time for a symbolic result goes into evaluating it afterwards: 50,000 terms decode in about 0.09 s and evaluate in a further 0.13 s. A file compressed by a library this build does not include gives `mxcodec`. `Protected`.

- `Protected`. `BinarySerialize` takes the options `CompressionMethod` and
  `CompressionLevel`.
- Data that is not valid gives a message and `$Failed`.

**Attributes:** `Protected`.

## References

**See also:** [BinarySerialize](../../file-io/BinarySerialize/), [Protected](../../expression-information/Protected/), [$Failed](../../control-flow/$Failed/)

- Y. Collet, *xxHash: fast digest algorithm*, XXH64 specification (the block checksum).
- Source: [`src/sciio/mx_read.c`](https://github.com/stblake/mathilda/blob/main/src/sciio/mx_read.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)

## Notes & additional examples

### Notes

`BinaryDeserialize[bytes]` gives the expression that `BinarySerialize` stored in a
`ByteArray`; `BinaryDeserialize[bytes, h]` wraps `h` around it before it is evaluated.

Invalid data gives a message and `$Failed`: `mxfmt` when it is not in the format,
`mxcor` when it is damaged or incomplete, `mxver` when a newer version wrote it. An
expression from an untrusted source can contain code that runs when the result is
evaluated; use `Hold` or `HoldComplete` as the second argument to inspect it first.
