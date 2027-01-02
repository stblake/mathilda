# $RootDirectory

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$RootDirectory`**

gives the root directory of the file system: "/", or the system drive's root on Windows.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

On macOS and Linux

```mathematica
In[1]:= $RootDirectory
Out[1]= "/"
```

The root is its own parent

```mathematica
In[2]:= ParentDirectory[$RootDirectory] === $RootDirectory
Out[2]= True
```

Going up far enough always ends there

```mathematica
In[3]:= ParentDirectory[Directory[], 100] === $RootDirectory
Out[3]= True
```

Build an absolute file name

```mathematica
In[4]:= FileNameJoin[{$RootDirectory, "tmp", "data.txt"}]
Out[4]= "/tmp/data.txt"
```

Search the top level only

```mathematica
In[5]:= FileNames["tmp", $RootDirectory]
Out[5]= {"/tmp"}
```

## Implementation notes

**What it is.** A `Protected` variable holding a string, set once by `files_init` with
`set_dir_variable("$RootDirectory", rootdir_string())`.

**How the value is found.** On Unix systems `rootdir_string` returns the constant `"/"`. On
Windows it takes the environment variable `SystemDrive`, or `C:` when that is missing, and
appends a backslash.

**Who reads it.** Nothing in the C sources reads the symbol; `ParentDirectory`, `FileNameJoin`
and the other path functions recognise a root by its form. The value includes the final
separator, unlike the other directory variables.

**Attributes:** `Protected`.

## References

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$RootDirectory` is the top of the file system: `"/"` on Unix systems, and the root of the
system drive, normally `"C:\\"`, on Windows. Windows has one root per drive, and the variable
names only that of the system drive.
