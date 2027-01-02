### Worked examples

```mathematica
In[1]:= Run["exit 0"]  (* 0 means success *)
In[2]:= Run["exit 1"]  (* the raw status: 256 times the exit code on Unix *)
In[3]:= Quotient[Run["exit 3"], 256]  (* recover the exit code *)
In[4]:= Run["test -d /tmp && test -r /tmp"]  (* shell syntax works *)
In[5]:= Run["echo hello > /tmp/mathilda_run.txt"]; ReadString["/tmp/mathilda_run.txt"]  (* send the output to a file to read it *)
In[6]:= Run["echo", 1/2, x^2, ">> /tmp/mathilda_run.txt"]; ReadList["/tmp/mathilda_run.txt", String]  (* several arguments are joined with spaces *)
In[7]:= If[Run["test -e /tmp/mathilda_run_missing"] === 0, "found", "missing"]  (* use the status as a test *)
In[8]:= n = 3; Run["test " <> ToString[n] <> " -gt 2"]  (* build a command from values *)
In[9]:= RunProcess[{"echo", "hello"}, "StandardOutput"]  (* the function to use when the output is wanted *)
```

### Notes

- What the command prints goes to the terminal. To get it as a string, use `RunProcess`.
- The command is interpreted by the shell, so never build one from text you do not trust;
  `RunProcess` passes arguments without interpreting them.
- On Windows the status is the exit code itself, not 256 times it.
- `TimeConstrained` does not interrupt `Run`; it does interrupt `RunProcess`.
