### Worked examples

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_put.m"]; Get["/tmp/mathilda_put.m"]  (* write an expression and read it back *)
In[2]:= {a, "text", 1/3} >> "/tmp/mathilda_put.m"; ReadString["/tmp/mathilda_put.m"]  (* the operator form; the old contents are gone *)
In[3]:= Put[a + b, Sin[c], {1, 2}, "/tmp/mathilda_put.m"]; ReadList["/tmp/mathilda_put.m", String]  (* several expressions, one on each line *)
In[4]:= ReadList["/tmp/mathilda_put.m", Expression]  (* read all of them; Get would return only the last *)
In[5]:= n = 10; Put[n!, "/tmp/mathilda_put.m"]; ReadString["/tmp/mathilda_put.m"]  (* the value is written, not the input *)
In[6]:= Put[Hold[n!], "/tmp/mathilda_put.m"]; ReadString["/tmp/mathilda_put.m"]  (* Hold keeps an expression unevaluated *)
In[7]:= Put["/tmp/mathilda_put.m"]; FileSize["/tmp/mathilda_put.m"]  (* with only a name, an empty file is made *)
In[8]:= out = OpenWrite["/tmp/mathilda_put.m"]; Put[a, out]; Put[b, out]; Close[out]; ReadList["/tmp/mathilda_put.m", String]  (* an open stream is written to and stays open *)
In[9]:= Put[1, File["/tmp/mathilda_put.m"]]; Get["/tmp/mathilda_put.m"]  (* File wrappers are accepted *)
In[10]:= Quiet[Put[1, "/tmp/mathilda_no_such_directory/put.m"]]  (* a file that cannot be written *)
```

### Notes

`Put[expr, "file"]`, or `expr >> "file"`, writes `expr` as input text, replacing what was in the
file. The directory must exist. `PutAppend`, or `>>>`, adds to the file instead.

The text form is readable and can be edited, and `Get` reads it back. For large data or exact
machine numbers use `Export["file.mx", expr]`. To save the definitions of a function use
`DumpSave`, since `Put[f, "file"]` writes only the name `f`. To write plain text without
quotes use `WriteString` or `Export`.
