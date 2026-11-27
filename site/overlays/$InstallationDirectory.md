### Worked examples

```mathematica
In[1]:= StringQ[$InstallationDirectory]  (* a string *)
```

```mathematica
In[1]:= DirectoryQ[$InstallationDirectory]  (* naming an existing directory *)
```

```mathematica
In[1]:= AbsoluteFileName[$InstallationDirectory] === $InstallationDirectory  (* already absolute and canonical *)
```

```mathematica
In[1]:= StringEndsQ[$InstallationDirectory, $PathnameSeparator]  (* no trailing separator *)
```

```mathematica
In[1]:= Attributes[$InstallationDirectory]  (* the variable is Protected *)
```

### Notes

- For a binary run from its source tree it is the tree root; for an installed build it is the prefix that contains `share/mathilda`.
- It is read off the directory that actually serves the bootstrap `init.m`, so changing the working directory does not affect it.
- The value is absolute, symlink-free, and has no trailing separator.
- Attributes: `Protected`.
