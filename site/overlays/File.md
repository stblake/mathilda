### Worked examples

```mathematica
In[1]:= Export["/tmp/mathilda_file.txt", "alpha beta\ngamma delta"]; f = File["/tmp/mathilda_file.txt"]  (* a wrapper around a name; it stays as it is *)
In[2]:= {Head[f], First[f]}  (* the name is its only part *)
In[3]:= ReadList[f, Word]  (* the reading functions take it in place of a string *)
In[4]:= ReadList[f, Word] === ReadList["/tmp/mathilda_file.txt", Word]  (* with the same result *)
In[5]:= {FileExistsQ[f], FileSize[f]}  (* and so do the functions that ask about a file *)
In[6]:= {FileBaseName[f], FileExtension[f]}  (* name functions accept it too *)
In[7]:= Put[x^2 + 1, File["/tmp/mathilda_file.m"]]; Get[File["/tmp/mathilda_file.m"]]  (* writing and loading *)
In[8]:= FileExistsQ[File["/tmp/mathilda_file_missing"]]  (* wrapping a name does not create or test the file *)
In[9]:= Cases[{1, "a string", f}, File[n_] :> FileNameTake[n]]  (* a pattern can tell a file from an ordinary string *)
```

### Notes

`File["name"]` marks a string as a file name. It is an inert head: it holds no open stream,
does not check that the file exists, and evaluates to itself. The file functions take the
name out of it, so `File["name"]` and `"name"` mean the same to them. Its use is in your own
code, where a pattern such as `File[_]` separates file names from other text.

An open file is a different object, an `InputStream` or `OutputStream`.
