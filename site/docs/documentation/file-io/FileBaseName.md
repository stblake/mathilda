# FileBaseName

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FileBaseName["file"]`**

gives the base name for a file without its extension.

**`FileBaseName["name.ext"]`**

gives "name".

**`FileBaseName["file.tar.gz"]`**

gives "file.tar" — only the final extension is split off.

<details>
<summary>Notes</summary>

FileBaseName drops all directory specifications. FileBaseName by default assumes pathname separators and other conventions suitable for your operating system.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Directory and extension are removed

```mathematica
In[1]:= FileBaseName["/tmp/data/report.txt"]
Out[1]= "report"
```

Only the last extension is split off

```mathematica
In[2]:= FileBaseName["archive.tar.gz"]
Out[2]= "archive.tar"
```

Without an extension the whole name is kept

```mathematica
In[3]:= FileBaseName["README"]
Out[3]= "README"
```

A leading dot does not start an extension

```mathematica
In[4]:= FileBaseName[".bashrc"]
Out[4]= ".bashrc"
```

Nor does a dot at the very end

```mathematica
In[5]:= FileBaseName["notes."]
Out[5]= "notes."
```

A name that ends in a separator has no file part

```mathematica
In[6]:= FileBaseName["/tmp/data/"]
Out[6]= ""
```

File wrappers are accepted

```mathematica
In[7]:= FileBaseName[File["/tmp/data/report.txt"]]
Out[7]= "report"
```

Use Map for a list of names

```mathematica
In[8]:= FileBaseName /@ {"ch1.tex", "ch2.tex", "index.html"}
Out[8]= {"ch1", "ch2", "index"}
```

Make the name of an output file

```mathematica
In[9]:= FileNameJoin[{"out", FileBaseName["/tmp/data/report.txt"] <> ".pdf"}]
Out[9]= "out/report.pdf"
```

Base name and extension make up the last component

```mathematica
In[10]:= With[{n = "figures/plot.v2.png"}, FileBaseName[n] <> "." <> FileExtension[n] === FileNameTake[n]]
Out[10]= True
```

## Implementation notes

**Algorithm.** `builtin_filebasename` takes the name from a string or `File["name"]`
(`file_arg_name`) and never touches the file system. `filename_component` returns the text
after the last `/`. `extension_offset` then walks back from the end of that component to the
last `.`. The dot separates an extension only when it is neither the first nor the last
character, so `.bashrc` and `notes.` have none. The result is the component up to, but not
including, that dot, or the whole component when there is no extension.

**Data structures.** One buffer of the length of the base name, copied into the returned string.

**Complexity / limits.** Linear in the length of the name. The separator is `/` only. A
leading `~` is not expanded, since only the text matters. An argument of another type leaves
the call unevaluated. `Protected`, not `Listable`.

- `Protected`.
- Pure string operation — does not touch the filesystem.
- Drops everything up to and including the final `/`.
- Only the last extension is split off: `FileBaseName["file.tar.gz"]` is `"file.tar"`.
- When the leaf has no extension, the leaf is returned verbatim (including trailing `.` or leading `.`).
- `File["name"]` is the same name as `"name"`.

**Attributes:** `Protected`.

## References

**See also:** [FileExtension](../../file-io/FileExtension/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

`FileBaseName` works on the text of the name. The file need not exist. It does not thread
over lists. An argument that is not a string or `File["name"]` leaves the call unevaluated.

Related functions: `FileExtension` for the part removed, `DirectoryName` for the directory,
`FileNameTake` for the last component with its extension.
