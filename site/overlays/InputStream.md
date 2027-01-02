### Worked examples

```mathematica
In[1]:= Export["/tmp/mathilda_inputstream.txt", "10 20 30\nforty fifty"]; in = OpenRead["/tmp/mathilda_inputstream.txt"];
In[2]:= {Head[in], First[in]}  (* OpenRead gives an InputStream that names its file *)
In[3]:= IntegerQ[Last[in]]  (* the second part is a number that identifies the open stream *)
In[4]:= Read[in, Number]  (* each Read goes on from where the last one ended *)
In[5]:= Read[in, {Number, Number}]
In[6]:= StreamPosition[in]  (* the position in the file, in bytes *)
In[7]:= ReadList[in, Word]  (* everything that is left *)
In[8]:= Read[in, Word]  (* at the end of the file *)
In[9]:= SetStreamPosition[in, 0]; Read[in, String]  (* go back to the start and read a line *)
In[10]:= Close[in]; Quiet[Read[in, String]]  (* after Close the object no longer stands for a stream *)
```

### Notes

`InputStream["name", n]` stands for a file that is open for reading. Make one with `OpenRead`,
pass it to `Read`, `ReadList`, `Skip`, `StreamPosition` or `SetStreamPosition`, and
end with `Close`. Writing `InputStream["file", 7]` yourself opens nothing.

`Read["file", type]` with a bare name also opens a stream and leaves it open, so that the next
`Read` of that name continues; `Close["file"]` ends it. `ReadList["file", ...]` opens the file,
reads it and closes it again.

`Streams[]` lists the streams that are open. The counterpart for writing is `OutputStream`.
