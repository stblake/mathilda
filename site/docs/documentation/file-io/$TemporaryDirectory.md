# $TemporaryDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$TemporaryDirectory`**

gives the directory for temporary files, from TMPDIR (or TEMP / TMP), else /tmp.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A string naming an existing directory

```mathematica
In[1]:= {StringQ[$TemporaryDirectory], DirectoryQ[$TemporaryDirectory]}
Out[1]= {True, True}
```

A trailing separator is stripped

```mathematica
In[2]:= StringEndsQ[$TemporaryDirectory, "/"]
Out[2]= False
```

A scratch file in the temporary directory

```mathematica
In[3]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_tmp_b5.txt"}]; WriteString[f, "scratch"]; Close[f];
```

The file exists and reads back

```mathematica
In[4]:= {FileType[f], ReadString[f]}
Out[4]= {File, "scratch"}
```

Clean up: the file is gone

```mathematica
In[5]:= DeleteFile[f]; FileExistsQ[f]
Out[5]= False
```

The variable is Protected

```mathematica
In[6]:= Attributes[$TemporaryDirectory]
Out[6]= {Protected}
```

## Implementation notes

**Algorithm.** Not a builtin: a Protected system variable set in `files_init` from `tempdir_from_env`. That helper takes the first non-empty of `TMPDIR`, `TEMP` and `TMP`, falls back to `/tmp` (`C:\Windows\Temp` on Windows), and drops any trailing separators.

**Data structures.** One string OwnValue, installed with `symtab_add_own_value`. Stripping the trailing separator means `FileNameJoin[{$TemporaryDirectory, "f"}]` never doubles it.

**Complexity / limits.** Computed once at startup. The directory is not created or checked; it is whatever the environment names.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- The value comes from `TMPDIR`, else `TEMP` or `TMP`, else `/tmp` (`C:\Windows\Temp` on Windows).
- A trailing separator is dropped, so joining a leaf with `FileNameJoin` gives a clean path.
- The value is fixed at startup. Use unique file names under it, and `DeleteFile` what you create.
- Attributes: `Protected`.
