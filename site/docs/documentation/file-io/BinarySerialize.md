# BinarySerialize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BinarySerialize[expr]`**

gives a ByteArray that holds expr exactly, in the binary MX format that Export\["file.mx", expr\] writes. BinaryDeserialize gives expr back. Options: CompressionMethod -\> None | "ZLIB" | "ZSTD", CompressionLevel.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= BinaryDeserialize[BinarySerialize[Unevaluated[1 + 1]], Hold]
Out[1]= Hold[1 + 1]
```

### Applications (8)

The bytes, as a ByteArray

```mathematica
In[2]:= b = BinarySerialize[{1, x, "s"}]; Head[b]
Out[2]= ByteArray
```

And back

```mathematica
In[3]:= BinaryDeserialize[b]
Out[3]= {1, x, "s"}
```

The format's signature, the letters MTHX

```mathematica
In[4]:= Take[Normal[First[b]], 4]
Out[4]= {77, 84, 72, 88}
```

Exact for every kind of number

```mathematica
In[5]:= v = {N[Pi, 50], 2^100, 1/3, <|"k" -> y^2|>}; BinaryDeserialize[BinarySerialize[v]] === v
Out[5]= True
```

A packed array stays packed

```mathematica
In[6]:= PackedArrayQ[BinaryDeserialize[BinarySerialize[N[Range[1000]]]]]
Out[6]= True
```

A repeated subexpression is stored once

```mathematica
In[7]:= e = z; Do[e = h[e, e], {20}]; {LeafCount[e], Length[First[BinarySerialize[e]]]}
Out[7]= {2097151, 204}
```

Objects without a text form survive

```mathematica
In[8]:= Normal[BinaryDeserialize[BinarySerialize[LinkedList[{1, 2, 3}]]]]
Out[8]= {1, 2, 3}
```

```mathematica
In[9]:= Length[First[BinarySerialize[Range[10^4], CompressionMethod -> "ZLIB"]]] < Length[First[BinarySerialize[Range[10^4]]]]
Out[9]= True
```

## Implementation notes

**Algorithm.** One pass over the expression (`mx_encode`) writes a *postfix* stream: the parts of a node come before the node, so the reader needs only a stack. The walk keeps its own stack too, and an expression a million levels deep does not use up the C stack. Integers are zigzag variable-length numbers, machine reals their eight bytes, big integers and arbitrary-precision reals their exact binary words (`mpz_export`; an odd mantissa and an exponent). Each symbol name is written once, in a table, and used by index.

A node that something else also refers to (reference count above one) is numbered when it is written, and later occurrences are a reference to the number. That is found through a hash table on the node's address, which ordinary unshared nodes never touch. `LinkedList` and the other containers with an identity are numbered by their payload, so two names for one list are still one list after reading.

Numeric buffers of 4 KiB and more do not pass through the stream. They are noted during the walk and then written directly from the array that owns them.

**Data structures.** Two growing byte buffers (symbols and nodes), a list of borrowed buffers, and open-addressing pointer tables for symbols and shared nodes. Everything is cut into blocks of at most 4 MiB, each with an XXH64 checksum and compressed on its own if asked. All of it is little-endian, whatever the machine. The layout is specified in `docs/design/mx_format.md`.

**Complexity / limits.** Linear in the number of *distinct* nodes plus the bytes of the arrays. Interrupts and `TimeConstrained` are polled every 65,536 nodes and at every block. A `CompiledFunction` is stored as its source and compiled again on reading. `Protected`; packed-aware, so arrays are never unpacked.

- `Protected`. `BinarySerialize` takes the options `CompressionMethod` and
  `CompressionLevel`.
- Data that is not valid gives a message and `$Failed`.

**Attributes:** `Protected`.

## References

**See also:** [BinaryDeserialize](../../file-io/BinaryDeserialize/), [Protected](../../expression-information/Protected/), [$Failed](../../control-flow/$Failed/)

- Y. Collet, *xxHash: fast digest algorithm*, XXH64 specification (the block checksum).
- Source: [`src/sciio/mx_write.c`](https://github.com/stblake/mathilda/blob/main/src/sciio/mx_write.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)

## Notes & additional examples

### Notes

`BinarySerialize[expr]` gives a `ByteArray` holding `expr` exactly, in the format
that `Export["file.mx", expr]` writes. The argument is evaluated first; wrap it in
`Unevaluated` to store it as it stands. Options: `CompressionMethod -> None`
(default), `"ZLIB"` or `"ZSTD"`, and `CompressionLevel`.

A `ByteArray` is a list of Integers in Mathilda, so it takes many times the memory of
the bytes it stands for. For large data write a file with `Export`.
