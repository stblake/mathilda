### Worked examples

```mathematica
In[1]:= StringQ[$InitialDirectory]  (* a full directory name, as a string *)
In[2]:= $InitialDirectory === Directory[]  (* at the start the two agree *)
In[3]:= SetDirectory["/tmp"]; $InitialDirectory === Directory[]  (* SetDirectory moves Directory[] only *)
In[4]:= SetDirectory[$InitialDirectory]; $InitialDirectory === Directory[]  (* go back to where the session began *)
In[5]:= Attributes[$InitialDirectory]
```

### Notes

`$InitialDirectory` is the working directory Mathilda had when it started. It does not change
when `SetDirectory` changes the working directory, so a script can always find files next to
the place it was started from. `ResetDirectory[]` undoes only the most recent `SetDirectory`;
`SetDirectory[$InitialDirectory]` returns in one step.

For the directory of the program itself see `$LaunchDirectory`.
