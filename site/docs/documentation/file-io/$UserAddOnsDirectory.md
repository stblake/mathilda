# $UserAddOnsDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$UserAddOnsDirectory`**

gives the per-user directory for add-ons to Mathilda; the same as $UserBaseDirectory.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A full directory name, as a string

```mathematica
In[1]:= StringQ[$UserAddOnsDirectory]
Out[1]= True
```

The same place under its add-on name

```mathematica
In[2]:= $UserAddOnsDirectory === $UserBaseDirectory
Out[2]= True
```

The folder to put your own packages in

```mathematica
In[3]:= apps = FileNameJoin[{$UserAddOnsDirectory, "Applications"}]; FileNameTake[apps]
Out[3]= "Applications"
```

Your directory is searched before the system-wide one

```mathematica
In[4]:= First /@ {Position[$Path, $UserAddOnsDirectory], Position[$Path, $AddOnsDirectory]}
Out[4]= {{2}, {4}}
```

A package placed there is found by Needs without a path

```mathematica
In[5]:= MemberQ[$Path, apps]
Out[5]= True
```

## Implementation notes

**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$UserAddOnsDirectory", userbasedir_from_env())`. `$UserBaseDirectory` and
`$PreferencesDirectory` are filled by the same function, so the three are equal.

**How the value is found.** `userbasedir_from_env` returns `MATHILDA_USERBASE` when it is set
and not empty. Otherwise it builds a name from the home directory (`home_from_env`):
`Library/Mathilda` on macOS and `.Mathilda` on other Unix systems. On Windows it uses
`%APPDATA%\Mathilda`, or `AppData\Roaming\Mathilda` under the home directory. When no home
directory is known the result is `NULL` and the variable is left without a value.

**Who reads it.** No C code reads the symbol. `readwrite_init` calls
`mathilda_user_base_directory`, a wrapper of the same function, to place the directory and
its `Applications` folder on `$Path` before the system-wide ones.

**Attributes:** `Protected`.

## References

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$UserAddOnsDirectory` is the per-user place for packages and add-ons. It always has the
value of `$UserBaseDirectory`: `~/Library/Mathilda` on macOS, `~/.Mathilda` on other Unix
systems, `%APPDATA%\Mathilda` on Windows. The environment variable `MATHILDA_USERBASE`,
read at startup, replaces it.

Its `Applications` folder is on `$Path`, ahead of the system-wide one, so your own copy of a
package is found first. Without a home directory the variable has no value.
