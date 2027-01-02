### Worked examples

```mathematica
In[1]:= StringQ[$LaunchDirectory]  (* a full directory name, as a string *)
In[2]:= DirectoryQ[$LaunchDirectory]  (* the directory exists: the running program is in it *)
In[3]:= SetDirectory["/tmp"]; d = $LaunchDirectory; ResetDirectory[]; d === $LaunchDirectory  (* independent of the working directory *)
In[4]:= Attributes[$LaunchDirectory]
```

### Notes

`$LaunchDirectory` is the directory that holds the Mathilda executable now running. It is not
the directory you started it from; that is `$InitialDirectory`. Nor is it always the directory
with the library files: for an installed copy the program is in `bin`, while
`$InstallationDirectory` is the prefix above it. For a program run from its own source tree
the two are the same.

Use it to start another copy of the same program from a script.
