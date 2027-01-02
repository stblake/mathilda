### Worked examples

```mathematica
In[1]:= FileExtension["/tmp/data/report.txt"]  (* the part after the last dot, without the dot *)
In[2]:= FileExtension["archive.tar.gz"]  (* only the last one *)
In[3]:= FileExtension["README"]  (* an empty string when there is none *)
In[4]:= {FileExtension[".bashrc"], FileExtension["notes."]}  (* a dot at the start or the end does not count *)
In[5]:= FileExtension["/home/v1.2/data"]  (* dots in directory names are ignored *)
In[6]:= FileExtension["photo.JPG"]  (* the case is kept *)
In[7]:= FileExtension[File["/tmp/a.csv"]]  (* File wrappers are accepted *)
In[8]:= Select[{"a.m", "b.txt", "c.m", "d"}, FileExtension[#] === "m" &]  (* pick the files of one type *)
In[9]:= GroupBy[{"a.m", "b.txt", "c.m"}, FileExtension]  (* sort names by type *)
```

### Notes

`FileExtension` works on the text of the name; the file need not exist and its contents are
not looked at. To compare extensions without regard to case, apply `ToLowerCase` first. It
does not thread over lists; use `Map`.

Related functions: `FileBaseName` for the name without the extension, `FileNameTake`,
`DirectoryName`.
