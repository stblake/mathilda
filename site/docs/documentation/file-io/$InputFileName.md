# $InputFileName

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$InputFileName`**

is the absolute path of the file currently being read by -file or Get, or "" when no file is being read.

<details>
<summary>Notes</summary>

System\`Private\`$InputFileName carries the same value.

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Empty outside any file read

```mathematica
In[1]:= $InputFileName
Out[1]= ""
```

A file that inspects its own name

```mathematica
In[2]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_ifn_b5.m"}]; WriteString[f, "{$InputFileName === AbsoluteFileName[\"" <> f <> "\"], FileNameTake[$InputFileName]}"]; Close[f];
```

Inside the read, the variable holds the absolute path

```mathematica
In[3]:= Get[f]
Out[3]= {True, "mthdoc_ifn_b5.m"}
```

Restored to empty once Get returns

```mathematica
In[4]:= $InputFileName
Out[4]= ""
```

Clean up

```mathematica
In[5]:= DeleteFile[f]
```

No attributes

```mathematica
In[6]:= Attributes[$InputFileName]
Out[6]= {}
```

## Implementation notes

**Algorithm.** Not a builtin: a system variable. `files_init` sets it to `""`. Each file read (`Get`, a `-file` script, an internal module load) calls `mth_input_file_enter`, which saves the previous value, resolves the path with `realpath` (`_fullpath` on Windows; the name as given when that fails) and installs it. `mth_input_file_leave` restores the saved value when the read finishes.

**Data structures.** One string OwnValue, set through `input_file_set`. The save-and-restore pairs nest, so a `Get` inside a file sees its own path, and the outer file sees its path again afterwards.

**Complexity / limits.** Constant cost per file read (one `realpath`). It carries no attributes, so it is not Protected.

**Attributes:** none registered.

## References

**See also:** [Get](../../file-io/Get/), [Needs](../../expression-information/Needs/), [Throw](../../control-flow/Throw/)

- Source: [`src/loadmodule.c`](https://github.com/stblake/mathilda/blob/main/src/loadmodule.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- Set while a `-file` script runs, and while `Get` or an internal module load reads a file; restored afterwards, so nested reads see the innermost file.
- The path is made absolute with `realpath` (symlinks resolved), so it matches `AbsoluteFileName` of the file.
- Outside any file read, including at the interactive prompt, it is `""`.
- No attributes.
