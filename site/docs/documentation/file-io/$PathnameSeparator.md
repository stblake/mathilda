# $PathnameSeparator

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$PathnameSeparator`**

gives the separator between directory names in a file name: "/", or "\\" on Windows.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The host separator

```mathematica
In[1]:= $PathnameSeparator
Out[1]= "/"
```

Always a single character

```mathematica
In[2]:= StringLength[$PathnameSeparator]
Out[2]= 1
```

The separator FileNameJoin uses by default

```mathematica
In[3]:= FileNameJoin[{"a", "b", "c.txt"}] === StringRiffle[{"a", "b", "c.txt"}, $PathnameSeparator]
Out[3]= True
```

Split a joined name back apart

```mathematica
In[4]:= StringSplit[FileNameJoin[{"x", "y", "z"}], $PathnameSeparator]
Out[4]= {"x", "y", "z"}
```

The variable is Protected

```mathematica
In[5]:= Attributes[$PathnameSeparator]
Out[5]= {Protected}
```

## Implementation notes

**Algorithm.** Not a builtin: a Protected system variable. `files_init` installs a one-character string built from the compile-time `HOST_SEP` (`'/'`, or `'\\'` on Windows).

**Data structures.** One string OwnValue. `HOST_SEP` is the same constant `FileNameJoin` uses as its default separator.

**Complexity / limits.** Fixed at build time for the host; it does not follow an `OperatingSystem` option.

**Attributes:** `Protected`.

## References

**See also:** [FileNameJoin](../../file-io/FileNameJoin/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- `"/"` on Unix and macOS, `"\\"` on Windows.
- It is the default separator of `FileNameJoin`; an explicit `OperatingSystem` option on `FileNameJoin` or `FileNameSplit` overrides it per call.
- Attributes: `Protected`.
