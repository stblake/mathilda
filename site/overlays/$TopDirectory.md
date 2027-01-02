### Worked examples

```mathematica
In[1]:= StringQ[$TopDirectory]  (* a full directory name, as a string *)
In[2]:= $TopDirectory === $InstallationDirectory  (* the older name of the same directory *)
In[3]:= DirectoryQ[$TopDirectory]  (* the installation exists *)
In[4]:= $TopDirectory = "/tmp"; $TopDirectory === $InstallationDirectory  (* the variable is protected, so the assignment has no effect *)
```

### Notes

`$TopDirectory` is the top directory of the Mathilda installation in use. It is the older name
of `$InstallationDirectory`, and new code should use that one. For a program run from its
source tree it is the root of the tree; for an installed copy it is the prefix that contains
`share/mathilda`.
