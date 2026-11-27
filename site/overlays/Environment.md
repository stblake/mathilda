### Worked examples

```mathematica
In[1]:= StringQ[Environment["HOME"]]  (* a set variable gives its value as a string *)
```

```mathematica
In[1]:= Environment["HOME"] === $HomeDirectory  (* the home directory variable is read from it at startup *)
```

```mathematica
In[1]:= Environment["MTHDOC_NO_SUCH_VARIABLE"]  (* an unset variable gives $Failed *)
```

```mathematica
In[1]:= Environment["HOME="]  (* a name containing = names no variable *)
```

```mathematica
In[1]:= Environment[""]  (* nor does the empty string *)
```

```mathematica
In[1]:= Quiet[Environment[3]]  (* a non-string stays unevaluated (Environment::string) *)
```

### Notes

- `Environment["var"]` gives the value of an operating-system environment variable as a string, or `$Failed` if it is not set.
- An empty name, or one containing `=`, is `$Failed`.
- A non-string argument emits `Environment::string` and the call stays unevaluated.
- Attributes: `Protected`.
