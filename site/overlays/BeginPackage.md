### Worked examples

```mathematica
In[1]:= {$Context, $ContextPath}  (* Before the package *)
In[2]:= BeginPackage["Geometry`"]; {$Context, $ContextPath}  (* New symbols now belong to the package, and only its own and the system symbols are found *)
In[3]:= area; Begin["`Private`"]  (* Naming area makes it public; then the private part begins *)
In[4]:= half[x_] := x/2; area[b_, h_] := half[b h]; $Context
In[5]:= End[]
In[6]:= EndPackage[]; {$Context, First[$ContextPath]}  (* The package stays on the search path *)
In[7]:= area[3, 4]
In[8]:= {Names["Geometry`*"], half[10]}  (* The helper is not visible outside *)
In[9]:= BeginPackage["Solids`", {"Geometry`"}]; $ContextPath  (* The second argument lists the packages that this one uses *)
In[10]:= prism[b_, h_, l_] := area[b, h] l; EndPackage[]; prism[3, 4, 10]
In[11]:= {MemberQ[$Packages, "Geometry`"], MemberQ[$Packages, "Solids`"]}
In[12]:= Quiet[Check[BeginPackage["Geometry"], "not a context"]]  (* A context name ends in a backquote *)
In[13]:= Attributes[BeginPackage]
```

### Notes

- ``BeginPackage["name`"]`` makes ``name` `` the current context and sets `$ContextPath` to ``{"name`", "System`"}``, so that symbols of the session cannot get into the package by accident. Its value is `Null`.
- ``BeginPackage["name`", {"need1`", ...}]`` puts the contexts of other packages on the path as well.
- `EndPackage[]` restores the former state and puts the new context in front of `$ContextPath`.
- Symbols are created when an input is read, not when it is evaluated. Put `BeginPackage`, `Begin`, `End` and the definitions on separate inputs or lines of a file.
- Attributes: `Protected`.
