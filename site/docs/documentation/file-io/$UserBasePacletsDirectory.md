# $UserBasePacletsDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$UserBasePacletsDirectory`**

gives the per-user directory for installed paclets: the Paclets folder of $UserBaseDirectory.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A full directory name, as a string

```mathematica
In[1]:= StringQ[$UserBasePacletsDirectory]
Out[1]= True
```

It lies directly in the per-user base directory

```mathematica
In[2]:= DirectoryName[$UserBasePacletsDirectory] === $UserBaseDirectory <> $PathnameSeparator
Out[2]= True
```

The folder name

```mathematica
In[3]:= Last[FileNameSplit[$UserBasePacletsDirectory]]
Out[3]= "Paclets"
```

The system-wide paclet directory is a different one

```mathematica
In[4]:= $UserBasePacletsDirectory === $BasePacletsDirectory
Out[4]= False
```

Fixed for the session

```mathematica
In[5]:= Attributes[$UserBasePacletsDirectory]
Out[5]= {Protected}
```

## Implementation notes

**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$UserBasePacletsDirectory", paclets_of(userbasedir_from_env()))`.

**How the value is found.** `userbasedir_from_env` gives the per-user base directory from
`MATHILDA_USERBASE` or the home directory, and `paclets_of` appends `Paclets`. When there is
no home directory `paclets_of` passes the `NULL` through, and `set_dir_variable` leaves the
symbol without a value; it is still marked `Protected`.

**Who reads it.** Nothing in the C sources reads the symbol. The directory is not on `$Path`
and is not created at startup.

**Attributes:** `Protected`.

## References

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$UserBasePacletsDirectory` names the per-user place for installed paclets, the `Paclets`
folder of `$UserBaseDirectory`. Mathilda has no paclet manager, so nothing is installed there
or loaded from there by itself; the variable only supplies the conventional name. Your own
packages belong in the `Applications` folder of `$UserBaseDirectory`, which is on `$Path`.

`MATHILDA_USERBASE`, read at startup, moves it together with `$UserBaseDirectory`.
