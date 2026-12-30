### Worked examples

```mathematica
In[1]:= Run["exit 0"]  (* 0 means success *)
```

```mathematica
In[1]:= Run["exit 1"]  (* the raw status: 256 times the exit code on Unix *)
```

```mathematica
In[1]:= Quotient[Run["exit 3"], 256]  (* recover the exit code *)
```

```mathematica
In[1]:= Run["test -d /tmp && test -r /tmp"]  (* shell syntax works *)
```

### Notes

- What the command prints goes to the terminal. To get it as a string, use `RunProcess`.
- The command is interpreted by the shell, so never build one from untrusted text; `RunProcess` passes arguments without interpreting them.
- `TimeConstrained` does not interrupt `Run`; it does interrupt `RunProcess`.
- Attributes: `Protected`.
