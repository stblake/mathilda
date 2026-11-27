### Worked examples

```mathematica
In[1]:= StringQ[$System]  (* a description string; its text depends on the build platform *)
```

```mathematica
In[1]:= StringContainsQ[$System, "64-bit"]  (* 64-bit builds say so in the description *)
```

```mathematica
In[1]:= StringContainsQ[$System, " "]  (* words are separated by spaces *)
```

```mathematica
In[1]:= Attributes[$System]  (* a read-only system constant *)
```

### Notes

- `$System` describes the platform the binary was compiled for, for example `"Mac OS X ARM (64-bit)"`, `"Linux x86 (64-bit)"` or `"Microsoft Windows (64-bit)"`. It is fixed at compile time by preprocessor tests, not detected at run time.
- `$SystemID` gives the short, dash-separated form of the same information.
- It is `Protected`.
