# $UserBaseDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$UserBaseDirectory`**

gives the base directory in which user-specific files to be loaded by Mathilda are conventionally placed, as a string: ~/Library/Mathilda on macOS, ~/.Mathilda on Unix, %APPDATA%\Mathilda on Windows. The MATHILDA\_USERBASE environment variable overrides it. Its folders Applications, Autoload and Kernel are created at startup, and Kernel/init.m is evaluated each time Mathilda starts, after that of $BaseDirectory.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A string

```mathematica
In[1]:= StringQ[$UserBaseDirectory]
Out[1]= True
```

It lives under the home directory

```mathematica
In[2]:= StringStartsQ[$UserBaseDirectory, $HomeDirectory]
Out[2]= True
```

The last component names the product (Mathilda or .Mathilda)

```mathematica
In[3]:= StringContainsQ[FileNameTake[$UserBaseDirectory], "Mathilda"]
Out[3]= True
```

Preferences share the per-user base directory

```mathematica
In[4]:= $UserBaseDirectory === $PreferencesDirectory
Out[4]= True
```

The variable is Protected

```mathematica
In[5]:= Attributes[$UserBaseDirectory]
Out[5]= {Protected}
```

## Implementation notes

**Algorithm.** Not a builtin: a Protected system variable set in `files_init` by `set_dir_variable("$UserBaseDirectory", userbasedir_from_env())`. `MATHILDA_USERBASE` wins; on Windows `%APPDATA%\Mathilda` comes next; otherwise the home directory from `home_from_env` is joined with `Library/Mathilda` (macOS), `AppData\Roaming\Mathilda` (Windows) or `.Mathilda` (Unix).

**Data structures.** One string OwnValue built with `dir_join`. `$PreferencesDirectory` is built by the same `userbasedir_from_env` call.

**Complexity / limits.** Computed once at startup. It is left unset when there is no home directory, and the directory need not exist.

**Attributes:** `Protected`.

## References

**See also:** [$BaseDirectory](../../file-io/$BaseDirectory/), [$HomeDirectory](../../file-io/$HomeDirectory/), [Protected](../../expression-information/Protected/), [$Path](../../file-io/$Path/), [InitializationValue](../../file-io/InitializationValue/), [Throw](../../control-flow/Throw/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- The per-user counterpart of `$BaseDirectory`: `~/Library/Mathilda` on macOS, `~/.Mathilda` on Linux and Unix, `%APPDATA%\Mathilda` on Windows.
- The `MATHILDA_USERBASE` environment variable replaces it, and moves `$PreferencesDirectory` with it.
- It is unset when there is no home directory. The directory need not exist.
- Attributes: `Protected`.
