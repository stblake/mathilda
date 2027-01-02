# $AddOnsDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$AddOnsDirectory`**

gives the system-wide directory for add-ons to Mathilda; the same as $BaseDirectory.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A full directory name, as a string

```mathematica
In[1]:= StringQ[$AddOnsDirectory]
Out[1]= True
```

The system-wide add-on tree is the base directory itself

```mathematica
In[2]:= $AddOnsDirectory === $BaseDirectory
Out[2]= True
```

So Get and Needs search it

```mathematica
In[3]:= MemberQ[$Path, $AddOnsDirectory]
Out[3]= True
```

Packages for all users go in its Applications folder

```mathematica
In[4]:= MemberQ[$Path, FileNameJoin[{$AddOnsDirectory, "Applications"}]]
Out[4]= True
```

The per-user directory is a different one

```mathematica
In[5]:= {$AddOnsDirectory === $UserAddOnsDirectory, Attributes[$AddOnsDirectory]}
Out[5]= {False, {Protected}}
```

## Implementation notes

**What it is.** A `Protected` variable holding a string. `files_init` sets it once, at
startup, with `set_dir_variable("$AddOnsDirectory", basedir_from_env())`. It is the same
function that fills `$BaseDirectory`, so the two are always equal.

**How the value is found.** `basedir_from_env` returns the environment variable
`MATHILDA_BASE` when it is set and not empty. Otherwise it returns a fixed name for the
platform: `/Library/Mathilda` on macOS, `%PROGRAMDATA%\Mathilda` on Windows
(`C:\ProgramData\Mathilda` when that variable is missing), `/usr/share/Mathilda` elsewhere.

**Who reads it.** No C code reads the symbol. `readwrite_init` calls the same C function to
put the directory and its `Applications` folder on `$Path`. The value is not updated when
the environment changes later, and the variable never checks that the directory exists.

**Attributes:** `Protected`.

## References

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$AddOnsDirectory` is where add-ons for every user of the machine are kept. It always has
the value of `$BaseDirectory`: `/Library/Mathilda` on macOS, `/usr/share/Mathilda` on other
Unix systems, `%PROGRAMDATA%\Mathilda` on Windows. The environment variable
`MATHILDA_BASE`, read at startup, replaces it.

Writing there usually needs administrator rights. For your own packages use
`$UserAddOnsDirectory`. The directory may not exist; test with `DirectoryQ`.
