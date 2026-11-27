### Worked examples

```mathematica
In[1]:= MemberQ[$Packages, "System`"]  (* the built-in contexts are listed from the start *)
```

```mathematica
In[1]:= Take[$Packages, -2]  (* the end of the initial list *)
```

```mathematica
In[1]:= ListQ[$Packages] && AllTrue[$Packages, StringQ]  (* a list of context strings *)
```

```mathematica
In[1]:= BeginPackage["B6PkgDemo`"]; hb6::usage = "hb6"; EndPackage[]; First[$Packages]  (* a package opened with BeginPackage is put at the front *)
```

```mathematica
In[1]:= Needs["B6PkgDemo`"]  (* already listed, so Needs does not try to load a file *)
```

### Notes

- `$Packages` lists the contexts of every package loaded in the session, most recent first. It starts as `{"Mathilda`", "System`", "Global`"}`.
- `BeginPackage` records its context there, whether the package came from a file or was typed in. `Needs` consults the list to load each package only once. `Get` always reads the file again.
- The value is an ordinary list of strings. Test membership with `MemberQ` rather than comparing the whole list, because the contents depend on what the session has loaded.
