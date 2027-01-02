### Worked examples

```mathematica
In[1]:= ByteCount[5]  (* One number *)
In[2]:= ByteCount[2^10000] > ByteCount[2^1000]  (* Large integers need more memory *)
In[3]:= ByteCount[{a, b, c}]  (* A list with three symbols: the list, its head and the elements *)
In[4]:= ByteCount[Range[1000]]  (* A packed list of integers takes 8 bytes for each element *)
In[5]:= ByteCount[Table[f[i], {i, 1000}]]  (* General expressions need far more *)
In[6]:= ByteCount[N[Pi, 1000]] - ByteCount[N[Pi, 100]]  (* The cost of 900 more digits *)
In[7]:= ByteCount[SparseArray[{1 -> 1}, 10^6]] < 1000  (* Only the nonzero elements are stored *)
In[8]:= v = Range[10^5]; {ByteCount[f[v, v]] > 2 ByteCount[v], ByteCount[v] == 64 + 8 10^5}  (* Shared parts are counted each time they occur *)
```

### Notes

`ByteCount[expr]` gives the number of bytes used to store `expr`. Parts that occur more than once are
counted once per occurrence even if they share memory, so the actual use can be smaller. The
numbers depend on the version and the platform; use them to compare representations. For the
memory of the whole process use `MemoryInUse`.
