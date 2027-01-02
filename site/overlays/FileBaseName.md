### Worked examples

```mathematica
In[1]:= FileBaseName["/tmp/data/report.txt"]  (* directory and extension are removed *)
In[2]:= FileBaseName["archive.tar.gz"]  (* only the last extension is split off *)
In[3]:= FileBaseName["README"]  (* without an extension the whole name is kept *)
In[4]:= FileBaseName[".bashrc"]  (* a leading dot does not start an extension *)
In[5]:= FileBaseName["notes."]  (* nor does a dot at the very end *)
In[6]:= FileBaseName["/tmp/data/"]  (* a name that ends in a separator has no file part *)
In[7]:= FileBaseName[File["/tmp/data/report.txt"]]  (* File wrappers are accepted *)
In[8]:= FileBaseName /@ {"ch1.tex", "ch2.tex", "index.html"}  (* use Map for a list of names *)
In[9]:= FileNameJoin[{"out", FileBaseName["/tmp/data/report.txt"] <> ".pdf"}]  (* make the name of an output file *)
In[10]:= With[{n = "figures/plot.v2.png"}, FileBaseName[n] <> "." <> FileExtension[n] === FileNameTake[n]]  (* base name and extension make up the last component *)
```

### Notes

`FileBaseName` works on the text of the name. The file need not exist. It does not thread
over lists. An argument that is not a string or `File["name"]` leaves the call unevaluated.

Related functions: `FileExtension` for the part removed, `DirectoryName` for the directory,
`FileNameTake` for the last component with its extension.
