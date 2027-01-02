# DirectoryName

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DirectoryName["name"]`**

gives the directory portion of a file name, including its final separator.

**`DirectoryName["name", n]`**

goes n levels up.

**`DirectoryName["/a/b/c.txt"]`**

gives "/a/b/"; a trailing separator names a directory, so DirectoryName\["/a/b/"\] gives "/a/".

<details>
<summary>Notes</summary>

DirectoryName gives "" when there is no directory portion. It is a pure string operation.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The directory part keeps its trailing separator

```mathematica
In[1]:= DirectoryName["/usr/local/bin/x"]
Out[1]= "/usr/local/bin/"
```

A second argument repeats the step

```mathematica
In[2]:= DirectoryName["/usr/local/bin/x", 2]
Out[2]= "/usr/local/"
```

Runs of separators collapse to one

```mathematica
In[3]:= DirectoryName["a//b///c.txt"]
Out[3]= "a/b/"
```

A bare name has no directory part

```mathematica
In[4]:= DirectoryName["c.txt"]
Out[4]= ""
```

A trailing separator is dropped before the last component

```mathematica
In[5]:= DirectoryName["/a/b/"]
Out[5]= "/a/"
```

Windows conventions treat a backslash as a separator

```mathematica
In[6]:= DirectoryName["a\\b\\c.txt", OperatingSystem -> "Windows"]
Out[6]= "a\\b\\"
```

File objects are accepted

```mathematica
In[7]:= DirectoryName[File["/x/y/z.m"]]
Out[7]= "/x/y/"
```

## Implementation notes

**Algorithm.** `builtin_directoryname` reads an optional trailing `OperatingSystem -> "Windows" | "Unix" | "MacOSX"` rule to decide whether a backslash also separates, then copies the name while collapsing runs of separators. Each of the `n` steps (default 1) drops trailing separators and then the final component, keeping the separator before it.

**Data structures.** One `malloc`'d copy of the name, edited in place by moving a length index; no filesystem access.

**Complexity / limits.** O(length of the name × n). Purely textual: the path need not exist, and `..` is not interpreted. A non-string first argument emits `DirectoryName::string`, a bad level `DirectoryName::intpm`.

- `Protected`.
- Pure string operation; it does not touch the filesystem.
- Runs of separators are collapsed first, and a trailing separator names a
  directory: `DirectoryName["/a/b/"]` is `"/a/"`.
- `""` when there is no directory portion (`"c.txt"`, `"/"`, or more levels than the path has).
- `DirectoryName::string` for a non-string, `DirectoryName::intpm` for a bad `n`,
  and `DirectoryName::argt` for a count other than 1 or 2. Each leaves the call
  unevaluated. `File["name"]` is the same name as `"name"` (the result is a string).
- `\` is also a separator on Windows.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

- `DirectoryName["name"]` is purely textual; the file need not exist.
- The result keeps a trailing separator (`"/usr/local/bin/"`), unlike `ParentDirectory`, which returns a canonical path without one and requires the directory to exist.
- `DirectoryName["name", n]` applies the step `n` times. `OperatingSystem -> "Windows"` also treats `\` as a separator.
- It does not thread over lists. Attributes: `Protected`.
