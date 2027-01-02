### Worked examples

```mathematica
In[1]:= BinaryDeserialize[BinarySerialize[{a + b, 2.5, "text"}]]
In[2]:= b = BinarySerialize[Unevaluated[1 + 1]]; BinaryDeserialize[b]  (* the result is evaluated, like any other *)
In[3]:= BinaryDeserialize[b, Hold]  (* unless a head is wrapped around it first *)
In[4]:= BinaryDeserialize[BinarySerialize[Compile[{{t, _Real}}, t^2 + 1]]][1.5]  (* compiled again on reading *)
In[5]:= Quiet[BinaryDeserialize[ByteArray[{1, 2, 3}]]]  (* bytes that are not in the format *)
In[6]:= Quiet[BinaryDeserialize[ByteArray[Drop[First[b], -1]]]]  (* a byte is missing at the end *)
```

### Notes

`BinaryDeserialize[bytes]` gives the expression that `BinarySerialize` stored in a
`ByteArray`; `BinaryDeserialize[bytes, h]` wraps `h` around it before it is evaluated.

Invalid data gives a message and `$Failed`: `mxfmt` when it is not in the format,
`mxcor` when it is damaged or incomplete, `mxver` when a newer version wrote it. An
expression from an untrusted source can contain code that runs when the result is
evaluated; use `Hold` or `HoldComplete` as the second argument to inspect it first.
