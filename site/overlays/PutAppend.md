### Worked examples

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_putappend.m"]; PutAppend[y, "/tmp/mathilda_putappend.m"]; ReadList["/tmp/mathilda_putappend.m", String]  (* the second expression goes on a new line *)
In[2]:= Sin[z] >>> "/tmp/mathilda_putappend.m"; ReadList["/tmp/mathilda_putappend.m", Expression]  (* the operator form *)
In[3]:= Get["/tmp/mathilda_putappend.m"]  (* Get evaluates every line and returns the last value *)
In[4]:= PutAppend[1, 2, 3, "/tmp/mathilda_putappend.m"]; Length[ReadList["/tmp/mathilda_putappend.m", String]]  (* several expressions in one call *)
In[5]:= Put["/tmp/mathilda_putappend_log.m"]; Do[PutAppend[{k, k!}, "/tmp/mathilda_putappend_log.m"], {k, 4}]; ReadList["/tmp/mathilda_putappend_log.m"]  (* keep a log of results in a loop *)
In[6]:= PutAppend["/tmp/mathilda_putappend_log.m"]; Length[ReadList["/tmp/mathilda_putappend_log.m"]]  (* with only a name, nothing is added and nothing is lost *)
In[7]:= DeleteFile["/tmp/mathilda_putappend_log.m"]; PutAppend[first, "/tmp/mathilda_putappend_log.m"]; Get["/tmp/mathilda_putappend_log.m"]  (* a missing file is created *)
In[8]:= Quiet[PutAppend[1, "/tmp/mathilda_no_such_directory/log.m"]]  (* a file that cannot be written *)
```

### Notes

`PutAppend[expr, "file"]`, or `expr >>> "file"`, writes `expr` as input text on a new line at the
end of the file, which is created if it does not exist. What is already there is kept; `Put`
replaces it.

The file is opened and closed on each call, so every result is on disk when the call ends. For
many small writes open the file once with `OpenAppend` and use `Write`.
