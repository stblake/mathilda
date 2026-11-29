### Worked examples

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_demo.m"]

In[2]:= FilePrint["/tmp/mathilda_demo.m"]
1 + x^2
```

### Notes

`FilePrint["file"]` writes the raw textual contents of the file to stdout and returns `Null`; it does not parse or evaluate the file (use `Get` for that).
