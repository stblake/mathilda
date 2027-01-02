### Worked examples

```mathematica
In[1]:= $Input  (* nothing is being read, so the name is empty *)
In[2]:= s = OpenWrite["/tmp/mathilda_input.m"]; WriteString[s, "{$Input, FileNameTake[$InputFileName]}"]; Close[s];
In[3]:= Get["/tmp/mathilda_input.m"]  (* while a file is read, $Input is its name *)
In[4]:= SetDirectory["/tmp"]; r = Get["mathilda_input.m"]; ResetDirectory[]; r  (* the name exactly as it was given to Get *)
In[5]:= s = OpenWrite["/tmp/mathilda_input2.m"]; WriteString[s, "before = $Input; Get[\"/tmp/mathilda_input.m\"]; {before, $Input}"]; Close[s];
In[6]:= Get["/tmp/mathilda_input2.m"]  (* a nested Get puts the outer name back when it ends *)
In[7]:= $Input  (* empty again *)
```

### Notes

`$Input` is the name of the file that `Get` is reading, spelled as it was given to `Get`. Use
`$InputFileName` for the absolute path, for example to find files that lie next to a
package: `FileNameJoin[{DirectoryName[$InputFileName], "data.txt"}]`. Both are `""` when no
file is being read, as at the prompt. A file run with the `-file` command line option sets
`$InputFileName` but leaves `$Input` empty.
