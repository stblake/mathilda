# $UserDocumentsDirectory

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`$UserDocumentsDirectory`**

gives the user's default directory for documents, as a string: ~/Documents (or XDG\_DOCUMENTS\_DIR on Unix), else the home directory when there is no Documents folder.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

A string

```mathematica
In[1]:= StringQ[$UserDocumentsDirectory]
Out[1]= True
```

Here it names an existing directory

```mathematica
In[2]:= DirectoryQ[$UserDocumentsDirectory]
Out[2]= True
```

Home/Documents, the home directory, or the XDG setting

```mathematica
In[3]:= MemberQ[{$HomeDirectory, FileNameJoin[{$HomeDirectory, "Documents"}]}, $UserDocumentsDirectory] || Environment["XDG_DOCUMENTS_DIR"] =!= $Failed
Out[3]= True
```

The variable is Protected

```mathematica
In[4]:= Attributes[$UserDocumentsDirectory]
Out[4]= {Protected}
```

## Implementation notes

**Algorithm.** Not a builtin: a Protected system variable set in `files_init` from `documentsdir_from_env`. On Linux and Unix a non-empty `XDG_DOCUMENTS_DIR` wins. Otherwise `<home>/Documents` is used when `stat` shows it is an existing directory, and the home directory itself when it is not.

**Data structures.** One string OwnValue built with `dir_join` (trailing separators trimmed).

**Complexity / limits.** Computed once at startup, with one `stat` call. Left unset when there is no home directory.

**Attributes:** `Protected`.

## References

**See also:** [$HomeDirectory](../../file-io/$HomeDirectory/), [Protected](../../expression-information/Protected/)

- Source: [`src/files.c`](https://github.com/stblake/mathilda/blob/main/src/files.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

- The value is `XDG_DOCUMENTS_DIR` when set (Linux and Unix only), else `~/Documents` when that directory exists, else `$HomeDirectory`.
- Because of the fallback, the value names an existing directory unless `XDG_DOCUMENTS_DIR` points somewhere that does not exist.
- Attributes: `Protected`.
