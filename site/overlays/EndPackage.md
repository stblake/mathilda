### Worked examples

```mathematica
In[1]:= BeginPackage["Units`"]; $ContextPath
In[2]:= toFeet[m_] := m/0.3048; Context[toFeet]  (* A small package with one function *)
In[3]:= EndPackage[]; {$Context, $ContextPath}  (* The former context is back and the package is first on the search path *)
In[4]:= {toFeet[3.048], Names["Units`*"]}  (* So its function is found by the short name *)
In[5]:= BeginPackage["Left`"]; Begin["`Private`"]; EndPackage[]; $Context  (* A Begin that is still open is closed too *)
In[6]:= BeginPackage["Units`"]; EndPackage[]; Count[$ContextPath, "Units`"]  (* Opened again, the package is not listed twice *)
In[7]:= MemberQ[$Packages, "Units`"]
In[8]:= Quiet[Check[EndPackage[], "no package open"]]  (* Without an open package EndPackage::noctx is issued *)
In[9]:= Head[Quiet[EndPackage[]]]  (* And the call stays as it is *)
In[10]:= Attributes[EndPackage]
```

### Notes

- `EndPackage[]` ends the package opened by `BeginPackage`. It restores `$Context` and `$ContextPath` and puts the context of the package in front of `$ContextPath`. Its value is `Null`.
- Symbols that were created in the package context itself are public. Those made between ``Begin["`Private`"]`` and `End[]` have a longer full name and are not found by their short name.
- If a public name already exists in ``Global` ``, the one that comes first on the path is used.
- Attributes: `Protected`.
