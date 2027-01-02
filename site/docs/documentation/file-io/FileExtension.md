# FileExtension

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FileExtension["file"]`**

gives the file extension for a file name.

**`FileExtension["name.ext"]`**

gives "ext".

<details>
<summary>Notes</summary>

FileExtension gives the extension that appears after the last . in a file name. If there are multiple endings to a file name, separated by ., FileExtension gives only the last one. FileExtension gives "" if there is no file extension, if the file name has the form of a directory name, or ends with a . character. FileExtension ignores any directory specification. FileExtension by default assumes pathname separators and other conventions suitable for your operating system.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The part after the last dot, without the dot

```mathematica
In[1]:= FileExtension["/tmp/data/report.txt"]
Out[1]= "txt"
```

Only the last one

```mathematica
In[2]:= FileExtension["archive.tar.gz"]
Out[2]= "gz"
```

An empty string when there is none

```mathematica
In[3]:= FileExtension["README"]
Out[3]= ""
```

A dot at the start or the end does not count

```mathematica
In[4]:= {FileExtension[".bashrc"], FileExtension["notes."]}
Out[4]= {"", ""}
```

Dots in directory names are ignored

```mathematica
In[5]:= FileExtension["/home/v1.2/data"]
Out[5]= ""
```

The case is kept

```mathematica
In[6]:= FileExtension["photo.JPG"]
Out[6]= "JPG"
```

File wrappers are accepted

```mathematica
In[7]:= FileExtension[File["/tmp/a.csv"]]
Out[7]= "csv"
```

Pick the files of one type

```mathematica
In[8]:= Select[{"a.m", "b.txt", "c.m", "d"}, FileExtension[#] === "m" &]
Out[8]= {"a.m", "c.m"}
```

Sort names by type

```mathematica
In[9]:= GroupBy[{"a.m", "b.txt", "c.m"}, FileExtension]
Out[9]= <|"m" -> {"a.m", "c.m"}, "txt" -> {"b.txt"}|>
```

## Implementation notes

**Algorithm.** `builtin_fileextension` takes the name from a string or `File["name"]`
(`file_arg_name`) and never touches the file system. `filename_component` returns the text
after the last `/`, so dots in directory names play no part. `extension_offset` scans that
component backwards for a `.` that is neither its first nor its last character and returns
the position after it, or the length of the component when there is no such dot. The result
is the text from that position on: the extension without its dot, or `""`.

**Data structures.** None beyond the returned string.

**Complexity / limits.** Linear in the length of the name. The separator is `/` only.
`FileBaseName` uses the same two helpers, so the two functions always split a name at the same
dot. An argument of another type leaves the call unevaluated. `Protected`, not `Listable`.

- `Protected`.
- Pure string operation — does not touch the filesystem.
- Returns `""` when the leaf has no extension, when it ends with `.`, when the leaf has only a leading `.` (e.g. `".bashrc"`), or when the path has the form of a directory (ends with `/`).
- Always ignores everything up to and including the final `/`.
- `File["name"]` is the same name as `"name"`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

`FileExtension` works on the text of the name; the file need not exist and its contents are
not looked at. To compare extensions without regard to case, apply `ToLowerCase` first. It
does not thread over lists; use `Map`.

Related functions: `FileBaseName` for the name without the extension, `FileNameTake`,
`DirectoryName`.
