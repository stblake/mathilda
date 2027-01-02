# $BasePacletsDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$BasePacletsDirectory`**

gives the system-wide directory for installed paclets: the Paclets folder of $BaseDirectory.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A full directory name, as a string

```mathematica
In[1]:= StringQ[$BasePacletsDirectory]
Out[1]= True
```

Its last component is always Paclets

```mathematica
In[2]:= FileNameTake[$BasePacletsDirectory]
Out[2]= "Paclets"
```

The Paclets folder of the base directory

```mathematica
In[3]:= $BasePacletsDirectory === FileNameJoin[{$BaseDirectory, "Paclets"}]
Out[3]= True
```

Get and Needs do not search it

```mathematica
In[4]:= MemberQ[$Path, $BasePacletsDirectory]
Out[4]= False
```

## Implementation notes

**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$BasePacletsDirectory", paclets_of(basedir_from_env()))`.

**How the value is found.** `basedir_from_env` gives the system-wide base directory: the
environment variable `MATHILDA_BASE`, or a fixed name for the platform. `paclets_of` then
appends the component `Paclets` with `dir_join`, which uses the separator of the host system.

**Who reads it.** Nothing in the C sources reads the symbol, and `readwrite_init` does not put
the directory on `$Path`. The startup code that creates the base tree makes `Applications`,
`Autoload` and `Kernel`, not `Paclets`, so the directory need not exist.

**Attributes:** `Protected`.

## References

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$BasePacletsDirectory` names the system-wide place for installed paclets, the `Paclets`
folder of `$BaseDirectory`. Mathilda has no paclet manager: it does not create the folder,
look in it, or load anything from it. The variable is there so that code which builds a path
from it gets a sensible name. To load a package that lies there, add its directory to `$Path`
or give `Get` the full file name.

`MATHILDA_BASE`, read at startup, moves `$BaseDirectory` and so this directory too.
