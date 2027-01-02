# $Input

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$Input`**

is the name of the file currently being read by Get, as given to Get, or "" when no file is being read.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

Nothing is being read, so the name is empty

```mathematica
In[1]:= $Input
Out[1]= ""
```

```mathematica
In[2]:= s = OpenWrite["/tmp/mathilda_input.m"]; WriteString[s, "{$Input, FileNameTake[$InputFileName]}"]; Close[s];
```

While a file is read, $Input is its name

```mathematica
In[3]:= Get["/tmp/mathilda_input.m"]
Out[3]= {"/tmp/mathilda_input.m", "mathilda_input.m"}
```

The name exactly as it was given to Get

```mathematica
In[4]:= SetDirectory["/tmp"]; r = Get["mathilda_input.m"]; ResetDirectory[]; r
Out[4]= {"mathilda_input.m", "mathilda_input.m"}
```

```mathematica
In[5]:= s = OpenWrite["/tmp/mathilda_input2.m"]; WriteString[s, "before = $Input; Get[\"/tmp/mathilda_input.m\"]; {before, $Input}"]; Close[s];
```

A nested Get puts the outer name back when it ends

```mathematica
In[6]:= Get["/tmp/mathilda_input2.m"]
Out[6]= {"/tmp/mathilda_input2.m", "/tmp/mathilda_input2.m"}
```

Empty again

```mathematica
In[7]:= $Input
Out[7]= ""
```

## Implementation notes

**What it is.** An ordinary variable whose value is a string. It starts as `""`.

**How it is set.** `readwrite_get`, the body of `Get`, calls
`mathilda_run_file_as(path, spec, ...)` with the name as the caller wrote it. That function
calls `mth_input_file_enter_as`, which saves the current values of `$InputFileName`,
``System`Private`$InputFileName`` and `$Input`, and stores the absolute path in the first two
and the given name in `$Input`. When the file ends, or an abort or `Throw` stops it,
`mth_input_file_leave` puts the three saved values back. Nested reads therefore restore the
name of the outer file.

**Limits.** Readers that have no name to give, such as the script runner in `src/repl.c` and the
loader of library modules, pass `NULL`, and then `$Input` is not changed. Binary MX files are decoded
without setting any of the three.

**Attributes:** none registered.

## References

**See also:** [Get](../../file-io/Get/), [Needs](../../expression-information/Needs/), [$InputFileName](../../file-io/$InputFileName/)

- Source: [`src/loadmodule.c`](https://github.com/stblake/mathilda/blob/main/src/loadmodule.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$Input` is the name of the file that `Get` is reading, spelled as it was given to `Get`. Use
`$InputFileName` for the absolute path, for example to find files that lie next to a
package: `FileNameJoin[{DirectoryName[$InputFileName], "data.txt"}]`. Both are `""` when no
file is being read, as at the prompt. A file run with the `-file` command line option sets
`$InputFileName` but leaves `$Input` empty.
