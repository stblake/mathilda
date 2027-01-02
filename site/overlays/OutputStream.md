### Worked examples

```mathematica
In[1]:= out = OpenWrite["/tmp/mathilda_outputstream.txt"]; {Head[out], First[out]}  (* OpenWrite gives an OutputStream that names its file *)
In[2]:= WriteString[out, "x = ", 5, "\n"]; Write[out, {a, b}]; Close[out]  (* Close returns the name of the file *)
In[3]:= ReadList["/tmp/mathilda_outputstream.txt", String]  (* WriteString writes text, Write an expression and a newline *)
In[4]:= out = OpenAppend["/tmp/mathilda_outputstream.txt"]; Head[out]  (* OpenAppend gives one that adds at the end *)
In[5]:= Put[c^2, out]; Close[out]; Last[ReadList["/tmp/mathilda_outputstream.txt", String]]  (* Put accepts an open stream and does not close it *)
In[6]:= First /@ Streams[]  (* the terminal is open from the start as two output streams *)
In[7]:= Quiet[Check[WriteString[out, "late"]; "written", "closed"]]  (* after Close the object no longer stands for a stream *)
```

### Notes

`OutputStream["name", n]` stands for a file that is open for writing; `n` identifies the stream.
Make one with `OpenWrite`, which starts an empty file, or `OpenAppend`, which adds to an
existing one. Pass it to `Write`, `WriteString` or `Put`, and end with `Close`. Writing
`OutputStream["file", 7]` yourself opens nothing.

Text may stay in a buffer until the stream is closed, so close it before reading the file.
`OutputStream["stdout", 1]` and `OutputStream["stderr", 2]` are the terminal. The counterpart
for reading is `InputStream`.
