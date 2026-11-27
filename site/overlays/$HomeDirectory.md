### Worked examples

```mathematica
In[1]:= StringQ[$HomeDirectory]  (* the value is a plain string *)
```

```mathematica
In[1]:= DirectoryQ[$HomeDirectory]  (* and it names an existing directory *)
```

```mathematica
In[1]:= Environment["HOME"] === $HomeDirectory  (* read from HOME at startup on Unix and macOS *)
```

```mathematica
In[1]:= FileType[$HomeDirectory]  (* a directory, as FileType reports it *)
```

```mathematica
In[1]:= StringStartsQ[$UserBaseDirectory, $HomeDirectory]  (* the per-user base directory lives under it *)
```

```mathematica
In[1]:= Attributes[$HomeDirectory]  (* the variable is Protected *)
```

### Notes

- `$HomeDirectory` is set once at startup from `HOME`; on Windows from `USERPROFILE`, or else `HOMEDRIVE` + `HOMEPATH`.
- A leading `~` in a file argument (`FileType["~"]`, `SetDirectory["~/x"]`) expands to the same home directory.
- `SetDirectory[]` with no argument changes to `$HomeDirectory`.
- Attributes: `Protected`.
