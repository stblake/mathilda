# $CacheBaseDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$CacheBaseDirectory`**

gives the per-user directory for cached data: ~/Library/Caches/Mathilda on macOS, $XDG\_CACHE\_HOME/Mathilda (else ~/.cache/Mathilda) on Unix, %LOCALAPPDATA%\Mathilda on Windows. The MATHILDA\_CACHE environment variable overrides it.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A full directory name, as a string

```mathematica
In[1]:= StringQ[$CacheBaseDirectory]
Out[1]= True
```

Caches are kept apart from settings and packages

```mathematica
In[2]:= $CacheBaseDirectory === $UserBaseDirectory
Out[2]= False
```

Build the name of a cache file

```mathematica
In[3]:= file = FileNameJoin[{$CacheBaseDirectory, "primes.mx"}]; {FileBaseName[file], FileExtension[file]}
Out[3]= {"primes", "mx"}
```

The value cannot be assigned; set MATHILDA_CACHE before starting instead

```mathematica
In[4]:= Attributes[$CacheBaseDirectory]
Out[4]= {Protected}
```

## Implementation notes

**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$CacheBaseDirectory", cachedir_from_env())`.

**How the value is found.** `cachedir_from_env` takes the first of these that exists:
`MATHILDA_CACHE`, used as it stands; on Windows `LOCALAPPDATA` with `Mathilda` appended; on
Unix systems other than macOS `XDG_CACHE_HOME` with `Mathilda` appended; and last a folder
under the home directory, `Library/Caches/Mathilda` on macOS, `AppData\Local\Mathilda` on
Windows, `.cache/Mathilda` elsewhere. Without a home directory the variable has no value.

**Who reads it.** Nothing in the C sources reads the symbol. It is a name for user code to
build paths from, and the directory is not created at startup.

**Attributes:** `Protected`.

## References

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$CacheBaseDirectory` is the per-user place for data that can be thrown away and computed
again:

| System | Value |
|---|---|
| macOS | `~/Library/Caches/Mathilda` |
| other Unix | `$XDG_CACHE_HOME/Mathilda`, else `~/.cache/Mathilda` |
| Windows | `%LOCALAPPDATA%\Mathilda` |

The environment variable `MATHILDA_CACHE`, read at startup, replaces all of these. Mathilda
does not create the directory; call `CreateDirectory` before writing to it. For files that
only matter during one session use `$TemporaryDirectory`.
