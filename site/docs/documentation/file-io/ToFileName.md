# ToFileName

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ToFileName[{"dir1", "dir2", ...}, "name"]`**

assembles a full file name from directory names and a file name.

**`ToFileName[dirs]`**

gives the directory with a trailing separator.  Superseded by FileNameJoin.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Directories and a file name

```mathematica
In[1]:= ToFileName[{"a", "b"}, "c.m"]
Out[1]= "a/b/c.m"
```

Directories alone end with a separator

```mathematica
In[2]:= ToFileName[{"a", "b"}]
Out[2]= "a/b/"
```

A single directory string

```mathematica
In[3]:= ToFileName["a", "c.m"]
Out[3]= "a/c.m"
```

A separator-only piece is the root

```mathematica
In[4]:= ToFileName[{"/", "usr", "lib"}, "x.so"]
Out[4]= "/usr/lib/x.so"
```

Empty pieces are skipped and separators never double

```mathematica
In[5]:= ToFileName[{"a/", "", "/b"}, "c"]
Out[5]= "a/b/c"
```

The same result as FileNameJoin here

```mathematica
In[6]:= ToFileName[{"a", "b"}, "c.m"] === FileNameJoin[{"a", "b", "c.m"}]
Out[6]= True
```

## Implementation notes

**Algorithm.** `builtin_tofilename` accepts a string or a list of strings for the directories and an optional string name. It appends each directory with `tfn_append`, which drops the piece's trailing separators (and its leading ones after a separator already written), writes one `/` after it, skips empty pieces, and treats a piece made only of separators as the root. The name is appended last without a trailing separator.

**Data structures.** One growable `char` buffer (starting at 64 bytes, doubled as needed).

**Complexity / limits.** O(total length). Purely textual. A non-string argument leaves the call unevaluated without a message.

**Attributes:** `Protected`.

## References

**See also:** [FileNameJoin](../../file-io/FileNameJoin/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

- `ToFileName` is the legacy file-name builder; `FileNameJoin` is the modern equivalent.
- Each directory is followed by exactly one `/`, so `ToFileName[{"a", "b"}]` is `"a/b/"`.
- Empty pieces are skipped, and doubled separators are collapsed at the joins.
- Attributes: `Protected`.
