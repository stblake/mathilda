### Worked examples

```mathematica
In[1]:= StringQ[$SystemID]  (* a short identifier; its text depends on the build platform *)
```

```mathematica
In[1]:= StringMatchQ[$SystemID, RegularExpression["[A-Za-z0-9-]+"]]  (* only letters, digits and dashes *)
```

```mathematica
In[1]:= StringContainsQ[$SystemID, " "]  (* no spaces, unlike $System *)
```

```mathematica
In[1]:= Attributes[$SystemID]  (* a read-only system constant *)
```

### Notes

- `$SystemID` is one of `"MacOSX-ARM64"`, `"MacOSX-x86-64"`, `"Linux-x86-64"`, `"Linux-ARM64"`, `"Windows-x86-64"` and similar. It is chosen at compile time, so it names the platform the binary was built for.
- Builds with the same `$SystemID` are binary compatible.
- It is `Protected`. `$SystemID = "x"` emits `Set::wrsym`.
