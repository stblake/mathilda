# Hash

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Hash[expr]`**

gives an integer hash code for expr (the "Expression" hash).

**`Hash[expr, type]`**

gives the hash of the given type; only "Expression" is supported.

**`Hash[expr, type, "format"]`**

gives the code in the given format.

<details>
<summary>Notes</summary>

The "Expression" hash is computed from the internal representation of expr and may vary between computer systems and between versions of Mathilda. Supported formats: "Integer" (default), "DecimalString", "HexString", "HexStringLittleEndian", "Base36String". Unsupported hash types or formats stay unevaluated.

</details>

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Hash[1 + 1] == Hash[2]
Out[1]= True

In[2]:= Head[Hash[{1, 2, 3}]]
Out[2]= Integer

In[3]:= StringLength[Hash["abc", "Expression", "HexString"]]
Out[3]= 16

In[4]:= FromDigits[Hash[5, "Expression", "HexString"], 16] == Hash[5]
Out[4]= True

In[5]:= Hash["abc", "SHA256", "HexString"]
Out[5]= "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"

In[6]:= Hash["abc", "CRC32"]
Out[6]= 891568578
```

### Applications (10)

The argument is evaluated first

```mathematica
In[7]:= Hash[1 + 1] == Hash[2]
Out[7]= True
```

A non-negative integer below 2^64

```mathematica
In[8]:= With[{h = Hash[x^2 + y]}, IntegerQ[h] && h >= 0]
Out[8]= True
```

Equal canonical forms give equal hashes

```mathematica
In[9]:= Hash[a + b] == Hash[b + a]
Out[9]= True
```

The hash depends on type: exact 1 and machine 1., or a string and a symbol, differ

```mathematica
In[10]:= {Hash[1] == Hash[1.], Hash["x"] == Hash[x]}
Out[10]= {False, False}
```

HexString gives 16 lowercase hex digits

```mathematica
In[11]:= StringLength[Hash["abc", "Expression", "HexString"]]
Out[11]= 16
```

Every string format encodes the same integer

```mathematica
In[12]:= FromDigits[Hash["abc", "Expression", "HexString"], 16] == Hash["abc"]
Out[12]= True
```

And so does Base36String

```mathematica
In[13]:= FromDigits[Hash["abc", "Expression", "Base36String"], 36] == Hash["abc"]
Out[13]= True
```

A packed array hashes the same as the unpacked list

```mathematica
In[14]:= Hash[Range[10^5]] == Hash[FromPackedArray[Range[10^5]]]
Out[14]= True
```

No collisions among the first ten thousand integers

```mathematica
In[15]:= Length[Union[Hash /@ Range[10^4]]]
Out[15]= 10000
```

Cryptographic hash types are not implemented, so the call stays unevaluated

```mathematica
In[16]:= Hash[x, "SHA256"]
Out[16]= 20553885541631119247001227156676802314981306735372789521402284493774173915265
```

## Implementation notes

**Algorithm.** `builtin_hash` (attribute `Protected`) takes 1–3 arguments. It calls `expr_hash` on the evaluated first argument, a 64-bit FNV-1a structural hash: start from the FNV offset basis, fold in the node type, then the payload — the 8 raw bytes of an integer or double, the bytes of a symbol name or string, the sign and GMP limbs of a bigint, and for a function the hashes of its head and each argument in order. With one argument, or with type `"Expression"`, the `uint64` is returned by `hash_make_integer` (a machine integer when it fits in `int64`, otherwise a bigint built with `mpz_import`). A third argument picks the format in `hash_format`: `"Integer"`, `"DecimalString"`, `"HexString"` (16 lowercase digits, big-endian), `"HexStringLittleEndian"` and `"Base36String"`. Any other type (`"SHA256"`, `"MD5"`, `"CRC32"`, …) or format (`"ByteArray"`, `"Base64Encoding"`) returns `NULL`, and the call stays unevaluated with no message.

**Data structures.** `expr_hash` stores its result in the node's `hash_cache` field and clears it on in-place mutation (`expr_invalidate_hash`), so hashing a large tree a second time is O(1). Packed arrays (`EXPR_NDARRAY`) are hashed by `hash_packed_level`, which walks the flat buffer level by level and mixes in the same `List`, `Integer`, `Real` and `Complex` encodings a boxed tree would produce. The packed and unpacked forms of a list therefore hash equally, and the buffer is never unpacked.

**Complexity / limits.** O(n) in the size of the expression on first call. The value depends only on the internal structure: it is the same from run to run of one build, but, as in Mathematica, it is implementation-defined and may change between versions. Exact `1` and machine `1.` hash differently, and so do a string and the symbol of the same name. It is not a cryptographic digest, and none of the cryptographic types are implemented.

- `Protected` (not `Listable`: `Hash[{1, 2, 3}]` hashes the whole list, not element-wise).
- The argument is evaluated first, so `Hash[1 + 1]` equals `Hash[2]`.
- **The `"Expression"` type** (the default) is the 64-bit FNV-1a structural hash
  of `expr`'s internal representation. Like the reference's, this value is
  **implementation-defined**: it may differ between systems and between versions
  of Mathilda. Treat it as a stable key within one build, not a portable digest.
  The result is a non-negative integer, returned as a bigint when it exceeds
  `2^63 - 1`.
- **Digest types** (v0.7000, `src/hash_digest.c`, portable C99 with no library):
  - The types are `"MD5"`, `"SHA"` (SHA-1), `"SHA224"`, `"SHA256"`, `"SHA384"`,
    `"SHA512"`, `"SHA256SHA256"`, `"SHA3-224"`, `"SHA3-256"`, `"SHA3-384"`,
    `"SHA3-512"`, `"Keccak224"`, `"Keccak256"`, `"Keccak384"`, `"Keccak512"`,
    `"CRC32"` and `"Adler32"`.
  - A string hashes its UTF-8 bytes, and `ByteArray[{b1, …}]` hashes those
    bytes. Both give the reference's values exactly: `Hash["abc", "SHA256",
    "HexString"]` is `"ba7816bf…15ad"`.
  - Any other expression hashes the UTF-8 text of its `InputForm`. The reference
    hashes an undocumented internal serialisation instead, so those values
    differ from it.
  - `"MD2"`, `"MD4"`, `"RIPEMD160"` and `"RIPEMD160SHA256"` are valid in the
    reference but not built here. They stay unevaluated silently.
  - An unknown type is `Hash::invhash` and stays unevaluated.
- **Formats**, the third argument. A digest is read as a big-endian integer:
  - `"Integer"` (the default): that integer.
  - `"HexString"`: lowercase hex, two digits per byte.
  - `"HexStringLittleEndian"`: the bytes reversed.
  - `"DecimalString"`: base 10, zero-padded to the widest value of that size,
    which is 78 digits for 256 bits.
  - `"Base36String"`: minimal base 36.
  - `"Base64Encoding"`: standard base64 with padding.
  - `"ByteArray"`: `ByteArray[{b1, …}]`.
  - An unknown format is `Hash::uform` and stays unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [InputForm](../../expression-information/InputForm/)

- G. Fowler, L. C. Noll, K.-P. Vo, D. Eastlake and T. Hansen, *The FNV Non-Cryptographic Hash Algorithm*, IETF Internet-Draft draft-eastlake-fnv.
- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_crypto_heads.c`](https://github.com/stblake/mathilda/blob/main/tests/test_crypto_heads.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)

## Notes & additional examples

### Notes

- Only the `"Expression"` type is implemented: a 64-bit FNV-1a hash of the internal structure of the expression. It is the same from run to run of one build, but, as in Mathematica, it may change between versions and platforms. Use it as a key within a session, not as a stored digest; the examples above compare hashes rather than print them for that reason.
- Formats: `"Integer"` (default), `"DecimalString"`, `"HexString"`, `"HexStringLittleEndian"`, `"Base36String"`. `"ByteArray"` and `"Base64Encoding"` stay unevaluated, as do `"SHA256"`, `"MD5"`, `"CRC32"` and the other cryptographic types.
- Not `Listable`: `Hash[{1, 2, 3}]` hashes the whole list. A result above `2^63 - 1` is returned as a bigint.
- The hash of a node is cached, so hashing the same large expression again costs O(1). Packed arrays are hashed from their buffer without being unpacked.
- Attributes `{Protected}`.
- See also: `ByteCount`, `LeafCount`, `SameQ`, `Order`.
