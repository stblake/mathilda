### Worked examples

```mathematica
In[1]:= StringQ[$BaseDirectory]  (* a string *)
```

```mathematica
In[1]:= FileNameTake[$BaseDirectory]  (* its last component is the product directory *)
```

```mathematica
In[1]:= StringEndsQ[$BaseDirectory, $PathnameSeparator]  (* no trailing separator *)
```

```mathematica
In[1]:= $BaseDirectory === $UserBaseDirectory  (* the system-wide and per-user directories are distinct *)
```

```mathematica
In[1]:= Attributes[$BaseDirectory]  (* the variable is Protected *)
```

### Notes

- The system-wide directory for configuration files, packages and init files: `/Library/Mathilda` (macOS), `/usr/share/Mathilda` (Linux and Unix), `%PROGRAMDATA%\Mathilda` (Windows).
- The `MATHILDA_BASE` environment variable replaces it; a trailing separator is dropped.
- The directory need not exist; `DirectoryQ[$BaseDirectory]` may be `False`.
- Attributes: `Protected`.
