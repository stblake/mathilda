# Environment

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Environment["var"]`**

gives the value of the operating-system environment variable var as a string, or $Failed if it is not set.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A set variable gives its value as a string

```mathematica
In[1]:= StringQ[Environment["HOME"]]
Out[1]= True
```

The home directory variable is read from it at startup

```mathematica
In[2]:= Environment["HOME"] === $HomeDirectory
Out[2]= True
```

An unset variable gives $Failed

```mathematica
In[3]:= Environment["MTHDOC_NO_SUCH_VARIABLE"]
Out[3]= $Failed
```

A name containing = names no variable

```mathematica
In[4]:= Environment["HOME="]
Out[4]= $Failed
```

Nor does the empty string

```mathematica
In[5]:= Environment[""]
Out[5]= $Failed
```

A non-string stays unevaluated (Environment::string)

```mathematica
In[6]:= Quiet[Environment[3]]
Out[6]= Environment[3]
```

## Implementation notes

**Algorithm.** `builtin_environment` requires one string argument (`Environment::string` otherwise, and the call stays unevaluated; `Environment::argx` for a wrong count). An empty name or a name containing `=` returns `$Failed` directly; otherwise `getenv` supplies the value, and `$Failed` is returned when it is not set.

**Data structures.** No state; the result is a fresh copy of the environment string.

**Complexity / limits.** One `getenv` lookup. Rejecting `=` matters: `getenv` on such a name could match a prefix of another variable's `NAME=value` entry.

- `Protected`.
- A non-string argument emits `Environment::string` and leaves the call
  unevaluated. A wrong argument count emits `Environment::argx`.
- A name that is empty or contains `=` names no variable: `$Failed`
  (`Environment["HOME="]` is not the value of `HOME`).

**Attributes:** `Protected`.

## References

**See also:** [$Failed](../../control-flow/$Failed/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_message.c`](https://github.com/stblake/mathilda/blob/main/tests/test_message.c)

## Notes & additional examples

### Notes

- `Environment["var"]` gives the value of an operating-system environment variable as a string, or `$Failed` if it is not set.
- An empty name, or one containing `=`, is `$Failed`.
- A non-string argument emits `Environment::string` and the call stays unevaluated.
- Attributes: `Protected`.
