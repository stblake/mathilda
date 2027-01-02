# ParentDirectory

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParentDirectory[]`**

gives the parent of the current working directory.

**`ParentDirectory["dir"]`**

gives the parent of the existing directory dir, as an absolute path.

**`ParentDirectory["dir", n]`**

goes n levels up; the root is its own parent.

<details>
<summary>Notes</summary>

A path that is not an existing directory gives ParentDirectory::dirnex.

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The parent of an existing directory

```mathematica
In[1]:= ParentDirectory["/usr/bin"]
Out[1]= "/usr"
```

A second argument climbs n levels

```mathematica
In[2]:= ParentDirectory["/usr/bin", 2]
Out[2]= "/"
```

The root is its own parent

```mathematica
In[3]:= ParentDirectory["/"]
Out[3]= "/"
```

Climbing stops at the root

```mathematica
In[4]:= ParentDirectory["/usr", 5]
Out[4]= "/"
```

No argument means the working directory

```mathematica
In[5]:= ParentDirectory[] === ParentDirectory[Directory[]]
Out[5]= True
```

A missing directory stays unevaluated (ParentDirectory::dirnex)

```mathematica
In[6]:= Quiet[ParentDirectory["/no/such/mthdoc"]]
Out[6]= ParentDirectory["/no/such/mthdoc"]
```

## Implementation notes

**Algorithm.** `builtin_parentdirectory` starts from the working directory (`cwd_dup`) when called with no arguments, or from `abs_existing` (`realpath`) of the given name, which must be an existing directory (`ParentDirectory::dirnex` otherwise). Each of the `n` steps (default 1) trims trailing separators and cuts at the last separator, keeping the separator of a root (`/` or a Windows `C:\`).

**Data structures.** One `malloc`'d canonical path, shortened in place.

**Complexity / limits.** One `realpath` call plus O(length × n). The root is its own parent, so a large `n` stops at the root. The result is canonical: symlinks in the input are resolved.

- `Protected`.
- A path that is not an existing directory emits `ParentDirectory::dirnex` and
  leaves the call unevaluated. `File["dir"]` is accepted. This differs from `DirectoryName`, which is a
  pure string operation.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [DirectoryName](../../file-io/DirectoryName/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)

## Notes & additional examples

### Notes

- `ParentDirectory["dir"]` requires an existing directory and returns a canonical absolute path with no trailing separator.
- For a purely textual parent of any name, use `DirectoryName`, which keeps a trailing separator and needs no filesystem.
- `ParentDirectory["dir", n]` climbs `n` levels; the root is its own parent.
- Attributes: `Protected`.
