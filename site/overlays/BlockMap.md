### Worked examples

```mathematica
In[1]:= BlockMap[f, {a, b, c, d, e, g}, 2]  (* The function gets one block at a time *)
In[2]:= BlockMap[Total, Range[12], 3]
In[3]:= BlockMap[f, Range[7], 3]  (* The last, incomplete block is dropped *)
In[4]:= BlockMap[f, {a, b, c, d}, 2, 1]  (* With the offset 1 the blocks overlap *)
In[5]:= BlockMap[Mean, {1, 4, 2, 8, 5, 9}, 3, 1]  (* A moving average *)
In[6]:= BlockMap[Max, {3, 1, 4, 1, 5, 9}, 3, 1]  (* A moving maximum *)
In[7]:= BlockMap[Last[#] - First[#] &, {1, 4, 9, 16, 25}, 2, 1]  (* Differences of neighbours *)
In[8]:= BlockMap[Total, {{1, 2}, {3, 4}, {5, 6}, {7, 8}}, 2]  (* Blocks of two rows of a matrix *)
In[9]:= FromDigits /@ Partition[{1, 2, 0, 7, 3, 1}, 2] === BlockMap[FromDigits, {1, 2, 0, 7, 3, 1}, 2]  (* The same as Map over Partition *)
In[10]:= BlockMap[f, {}, 2]
In[11]:= Attributes[BlockMap]
```

### Notes

- `BlockMap[f, list, n]` cuts `list` into blocks of `n` elements and gives `{f[block1], f[block2], ...}`. `BlockMap[f, list, n, d]` starts a new block every `d` elements; the default is `d = n`.
- Only complete blocks are used.
- Each block is passed as one list. To pass its elements as separate arguments write `BlockMap[Apply[f, #] &, list, n]`.
- Attributes: `Protected`.
