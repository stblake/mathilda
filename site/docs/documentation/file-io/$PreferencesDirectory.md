# $PreferencesDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$PreferencesDirectory`**

gives the directory in which user preferences for Mathilda are stored, as a string: the per-user base directory ($UserBaseDirectory), e.g. ~/Library/Mathilda on macOS.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A string

```mathematica
In[1]:= StringQ[$PreferencesDirectory]
Out[1]= True
```

The same directory as the per-user base

```mathematica
In[2]:= $PreferencesDirectory === $UserBaseDirectory
Out[2]= True
```

It lives under the home directory

```mathematica
In[3]:= StringStartsQ[$PreferencesDirectory, $HomeDirectory]
Out[3]= True
```

The variable is Protected

```mathematica
In[4]:= Attributes[$PreferencesDirectory]
Out[4]= {Protected}
```

## Implementation notes

**Algorithm.** Not a builtin: a Protected system variable. `files_init` sets it with `set_dir_variable("$PreferencesDirectory", userbasedir_from_env())`, the same helper that computes `$UserBaseDirectory`, so preferences live in the per-user base directory on every platform.

**Data structures.** One string OwnValue, an independent copy of the per-user base path.

**Complexity / limits.** Computed once at startup; follows `MATHILDA_USERBASE`. Left unset without a home directory; the directory need not exist.

**Attributes:** `Protected`.

## References

**See also:** [$UserBaseDirectory](../../file-io/$UserBaseDirectory/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- `$PreferencesDirectory` equals `$UserBaseDirectory`: `~/Library/Mathilda` on macOS, `~/.Mathilda` on Unix, `%APPDATA%\Mathilda` on Windows.
- Setting `MATHILDA_USERBASE` before startup moves both variables.
- Attributes: `Protected`.
