### Worked examples

```mathematica
In[1]:= b = BinarySerialize[{1, x, "s"}]; Head[b]  (* the bytes, as a ByteArray *)
In[2]:= BinaryDeserialize[b]  (* and back *)
In[3]:= Take[Normal[First[b]], 4]  (* the format's signature, the letters MTHX *)
In[4]:= v = {N[Pi, 50], 2^100, 1/3, <|"k" -> y^2|>}; BinaryDeserialize[BinarySerialize[v]] === v  (* exact for every kind of number *)
In[5]:= PackedArrayQ[BinaryDeserialize[BinarySerialize[N[Range[1000]]]]]  (* a packed array stays packed *)
In[6]:= e = z; Do[e = h[e, e], {20}]; {LeafCount[e], Length[First[BinarySerialize[e]]]}  (* a repeated subexpression is stored once *)
In[7]:= Normal[BinaryDeserialize[BinarySerialize[LinkedList[{1, 2, 3}]]]]  (* objects without a text form survive *)
In[8]:= Length[First[BinarySerialize[Range[10^4], CompressionMethod -> "ZLIB"]]] < Length[First[BinarySerialize[Range[10^4]]]]
```

### Notes

`BinarySerialize[expr]` gives a `ByteArray` holding `expr` exactly, in the format
that `Export["file.mx", expr]` writes. The argument is evaluated first; wrap it in
`Unevaluated` to store it as it stands. Options: `CompressionMethod -> None`
(default), `"ZLIB"` or `"ZSTD"`, and `CompressionLevel`.

A `ByteArray` is a list of Integers in Mathilda, so it takes many times the memory of
the bytes it stands for. For large data write a file with `Export`.
