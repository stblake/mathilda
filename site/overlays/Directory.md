### Worked examples

```mathematica
In[1]:= StringQ[Directory[]]  (* the working directory, as a string *)
```

```mathematica
In[1]:= Directory[] === AbsoluteFileName["."]  (* it is absolute and canonical *)
```

```mathematica
In[1]:= old = Directory[]; SetDirectory[$TemporaryDirectory] === Directory[]  (* SetDirectory changes it *)
```

```mathematica
In[1]:= ResetDirectory[] === old  (* and ResetDirectory returns to the old one *)
```

```mathematica
In[1]:= Directory[] === old  (* back where the session started *)
```

### Notes

- `Directory[]` gives the current working directory as an absolute path.
- Relative file names in every file builtin are resolved against it.
- Change it with `SetDirectory` and restore it with `ResetDirectory`.
- Attributes: `Protected`.
