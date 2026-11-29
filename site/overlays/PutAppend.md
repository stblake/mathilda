### Worked examples

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_demo.m"]

In[2]:= PutAppend[y, "/tmp/mathilda_demo.m"]

In[3]:= FilePrint["/tmp/mathilda_demo.m"]
1 + x^2
y
```

### Notes

`PutAppend[expr, "file"]` (equivalently `expr >>> "file"`) adds `expr` on a new line at the end of the file, creating the file if it does not exist.
