# FileNameTake

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FileNameTake["name"]`**

gives the last component of a file name.

**`FileNameTake["name", n]`**

gives the first n components; -n the last n; {k} the k-th;

<details>
<summary>Notes</summary>

{m, n} components m through n.  Components are those of FileNameSplit.

</details>

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The last component by default

```mathematica
In[1]:= FileNameTake["a/b/c.txt"]
Out[1]= "c.txt"
```

The first two components, rejoined

```mathematica
In[2]:= FileNameTake["a/b/c.txt", 2]
Out[2]= "a/b"
```

The last two

```mathematica
In[3]:= FileNameTake["a/b/c.txt", -2]
Out[3]= "b/c.txt"
```

Just the second

```mathematica
In[4]:= FileNameTake["a/b/c.txt", {2}]
Out[4]= "b"
```

The root is a component of an absolute name

```mathematica
In[5]:= FileNameTake["/a/b/c.txt", 1]
Out[5]= "/"
```

An index out of range gives ""; a count is capped at the whole name

```mathematica
In[6]:= {FileNameTake["a/b/c.txt", {5}], FileNameTake["a/b/c.txt", 10]}
Out[6]= {"", "a/b/c.txt"}
```

A trailing separator is ignored

```mathematica
In[7]:= FileNameTake["a/b/"]
Out[7]= "b"
```

## Implementation notes

**Algorithm.** `builtin_filenametake` splits the name with `fnt_split` (a leading separator becomes a root component `""`; empty components and trailing separators are dropped), resolves the spec into a component range, and rejoins it with `fnt_join`. A spec of `n` / `-n` takes the first / last n; `{k}` takes the k-th (negative from the end); `{m, k}` takes m through k; no spec takes the last component. Indices outside the name select nothing.

**Data structures.** A transient `char**` component array, freed by `fnt_free`, and one joined string.

**Complexity / limits.** O(length of the name). Purely textual: no filesystem access. Any other spec emits `FileNameTake::seqso` and the call stays unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [FileNameSplit](../../file-io/FileNameSplit/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_import_url.c`](https://github.com/stblake/mathilda/blob/main/tests/test_import_url.c)

## Notes & additional examples

### Notes

- Components are those `FileNameSplit` gives: a leading separator is the root component, and empty components are dropped.
- Specs: none (the last component), `n` or `-n` (first or last n; the whole name if fewer), `{k}`, and `{m, k}`.
- An index outside the name gives `""` rather than an error; an unrecognised spec emits `FileNameTake::seqso`.
- Purely textual. Attributes: `Protected`.
