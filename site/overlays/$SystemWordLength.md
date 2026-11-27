### Worked examples

```mathematica
In[1]:= MemberQ[{32, 64}, $SystemWordLength]  (* the pointer width in bits *)
```

```mathematica
In[1]:= IntegerQ[$SystemWordLength]  (* an integer *)
```

```mathematica
In[1]:= $SystemWordLength / 8  (* the pointer size in bytes *)
```

```mathematica
In[1]:= Attributes[$SystemWordLength]  (* a read-only system constant *)
```

### Notes

- `$SystemWordLength` is `CHAR_BIT * sizeof(void*)` of the build: 64 on every current target, 32 on a 32-bit build.
- It describes pointers, not machine integers. Mathilda's machine integers are always 64-bit (`int64_t`), whatever the word length.
- It is `Protected`.
