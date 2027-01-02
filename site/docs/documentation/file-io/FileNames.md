# FileNames

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FileNames[]`**

lists all files in the current working directory.

**`FileNames[forms]`**

lists the files whose names match forms: a string pattern such as "\*.m", a StringExpression, a RegularExpression, or a list of these.

**`FileNames[forms, dirs]`**

searches the directory or list of directories dirs and prefixes each name with its directory.

**`FileNames[forms, dirs, n]`**

searches subdirectories down to depth n (an integer or Infinity).

<details>
<summary>Notes</summary>

Directories count as entries. A form containing a separator, e.g. "sub/\*.m", searches that subdirectory. The result is sorted. Option: IgnoreCase -\> Automatic (case-insensitive on macOS and Windows).

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Four scratch files

```mathematica
In[1]:= fs = FileNameJoin[{$TemporaryDirectory, #}] & /@ {"mthdoc_fn_a.m", "mthdoc_fn_b.m", "mthdoc_fn_c.txt", "mthdoc_fn_D.M"}; Scan[(WriteString[#, "1"]; Close[#]) &, fs];
```

A wildcard form in a given directory

```mathematica
In[2]:= FileNameTake /@ FileNames["mthdoc_fn_*", $TemporaryDirectory]
Out[2]= {"mthdoc_fn_a.m", "mthdoc_fn_b.m", "mthdoc_fn_c.txt", "mthdoc_fn_D.M"}
```

Case-sensitive matching

```mathematica
In[3]:= FileNameTake /@ FileNames["mthdoc_fn_*.m", $TemporaryDirectory, IgnoreCase -> False]
Out[3]= {"mthdoc_fn_a.m", "mthdoc_fn_b.m"}
```

Case-insensitive matching also picks up .M

```mathematica
In[4]:= FileNameTake /@ FileNames["mthdoc_fn_*.m", $TemporaryDirectory, IgnoreCase -> True]
Out[4]= {"mthdoc_fn_a.m", "mthdoc_fn_b.m", "mthdoc_fn_D.M"}
```

A list of forms, merged and sorted

```mathematica
In[5]:= FileNameTake /@ FileNames[{"mthdoc_fn_*.txt", "mthdoc_fn_a*"}, $TemporaryDirectory]
Out[5]= {"mthdoc_fn_a.m", "mthdoc_fn_c.txt"}
```

A regular expression

```mathematica
In[6]:= FileNameTake /@ FileNames[RegularExpression["mthdoc_fn_[ab]\\.m"], $TemporaryDirectory]
Out[6]= {"mthdoc_fn_a.m", "mthdoc_fn_b.m"}
```

Without a directory argument, names in the working directory come back bare

```mathematica
In[7]:= SetDirectory[$TemporaryDirectory]; r = FileNames["mthdoc_fn_*.txt", IgnoreCase -> False]; ResetDirectory[]; r
Out[7]= {"mthdoc_fn_c.txt"}
```

Clean up: nothing matches now

```mathematica
In[8]:= DeleteFile[fs]; FileNames["mthdoc_fn_*", $TemporaryDirectory]
Out[8]= {}
```

## Implementation notes

**Algorithm.** `builtin_filenames` reads the `IgnoreCase` option (default `Automatic`: case-insensitive on macOS and Windows) from `Options[FileNames]` and any trailing rule, then the directory list and depth (`Infinity` or a bignum is unlimited; `0` lists the working directory with bare names). For each form, `fn_search_form` moves any directory part of a string form onto the directories and compiles the rest with `regex_rules_build_opts` (anchored, with string-pattern wildcards). `fn_walk` lists each directory with `opendir`/`readdir`, keeps entries whose name matches, and recurses into subdirectories while depth allows.

**Data structures.** Matches collect in an `FnList` (a growable `Expr**`). At the end they are sorted with `qsort` on `expr_compare` and duplicates from overlapping forms are dropped.

**Complexity / limits.** O(entries visited × forms), plus an O(m log m) sort of the m matches. Subdirectories are detected with `lstat`, so symlinked directories are listed but not followed (no cycles). A directory that cannot be opened contributes nothing.

- `Protected`. Option `IgnoreCase -> Automatic`, which is case-insensitive on
  macOS and Windows and case-sensitive elsewhere. `True` or `False` overrides it.
- `forms` is a string pattern (`"*.m"`, with `*` and `@`), a `StringExpression`,
  a `RegularExpression`, or a list of these. It is matched against each
  entry's name.
- A string form containing a separator moves its directory part onto the
  search directory: `FileNames["sub/*.m"]` is `{"sub/d.m"}`.
- With `dirs` given, each name carries its directory (`"sub/d.m"`, `"./a.m"`).
  Without `dirs`, names are bare.
- Hidden files and directories count as entries. Subdirectories are found with
  `lstat`, so a symlinked directory is listed but not followed.
- The result is canonically sorted with duplicates removed. A missing
  directory contributes nothing.
- Depth `0` follows WL: `dirs` is ignored and the working directory is listed.
  A negative depth emits `FileNames::innf` and leaves the call unevaluated.
- Needs the PCRE2 string-pattern engine, like `StringMatchQ`.

**Attributes:** `Protected`.

## References

**See also:** [Infinity](../../mathematical-constants/Infinity/), [Protected](../../expression-information/Protected/), [True](../../control-flow/True/), [False](../../control-flow/False/), [StringExpression](../../string-operations/StringExpression/), [RegularExpression](../../string-operations/RegularExpression/), [StringMatchQ](../../string-operations/StringMatchQ/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_import_url.c`](https://github.com/stblake/mathilda/blob/main/tests/test_import_url.c)
- Tests: [`tests/test_mx.c`](https://github.com/stblake/mathilda/blob/main/tests/test_mx.c)

## Notes & additional examples

### Notes

- Forms may be string patterns (`*` matches any run of characters), `StringExpression`s, `RegularExpression`s, or a list of these; they match each entry's name.
- The result is sorted canonically without duplicates, and directories count as entries.
- The default `IgnoreCase -> Automatic` follows the host: case-insensitive on macOS and Windows, case-sensitive elsewhere. Pass it explicitly for portable results.
- The third argument is the depth (`Infinity` for the whole tree). Symlinked directories are not followed. Attributes: `Protected`.
