### Worked examples

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_fileexistsq.m"]; FileExistsQ["/tmp/mathilda_fileexistsq.m"]  (* the file was just written *)
In[2]:= FileExistsQ["/tmp/mathilda_fileexistsq_missing.m"]  (* nothing of that name *)
In[3]:= FileExistsQ["/tmp"]  (* a directory counts as well *)
In[4]:= {FileExistsQ["/tmp"], DirectoryQ["/tmp"], FileType["/tmp"]}  (* DirectoryQ and FileType tell the kinds apart *)
In[5]:= FileExistsQ["~"]  (* a leading ~ stands for the home directory *)
In[6]:= FileExistsQ[File["/tmp/mathilda_fileexistsq.m"]]  (* File wrappers are accepted *)
In[7]:= SetDirectory["/tmp"]; r = FileExistsQ["mathilda_fileexistsq.m"]; ResetDirectory[]; r  (* a relative name is looked up in the current directory *)
In[8]:= If[FileExistsQ["/tmp/mathilda_fileexistsq.m"], Get["/tmp/mathilda_fileexistsq.m"], "no cache"]  (* read a file only if it is there *)
In[9]:= DeleteFile["/tmp/mathilda_fileexistsq.m"]; FileExistsQ["/tmp/mathilda_fileexistsq.m"]  (* gone after DeleteFile *)
```

### Notes

`FileExistsQ["name"]` is `True` when anything has that name: a file, a directory, or a
symbolic link, even one whose target is missing. It says nothing about permission to read.

The name is taken relative to `Directory[]`. `$Path` is not searched, so a package that
`Get` can find may still give `False`. An argument that is not a string or `File["name"]`
leaves the call unevaluated; use `Map` for a list of names.
