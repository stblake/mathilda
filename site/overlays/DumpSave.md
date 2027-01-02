### Worked examples

```mathematica
In[1]:= area[r_] := Pi r^2; area[w_, h_] := w h; area::usage = "area[r] or area[w, h]";
In[2]:= DumpSave["/tmp/mathilda_dumpsave.mx", area]  (* gives the list of what was saved *)
In[3]:= ClearAll[area]; area[2]  (* the definitions are gone *)
In[4]:= Get["/tmp/mathilda_dumpsave.mx"]; {area[2], area[2, 5], area::usage}  (* rules and messages are back *)
In[5]:= fib[n_] := fib[n] = fib[n - 1] + fib[n - 2]; fib[1] = fib[2] = 1; fib[100]
In[6]:= DumpSave["/tmp/mathilda_dumpsave2.mx", {area, fib}]  (* several symbols in one file *)
In[7]:= ClearAll[fib]; Get["/tmp/mathilda_dumpsave2.mx"]; Length[DownValues[fib]]  (* remembered values are definitions, so they are kept *)
In[8]:= m[1] = "saved"; DumpSave["/tmp/mathilda_dumpsave3.mx", m]; ClearAll[m];
In[9]:= m[1] = "new"; m[2] = "kept"; Get["/tmp/mathilda_dumpsave3.mx"]; {m[1], m[2]}  (* loading adds to the definitions that are there *)
In[10]:= DumpSave["/tmp/mathilda_dumpsave4.mx", fib, CompressionMethod -> "ZLIB"]  (* a smaller file *)
```

### Notes

`DumpSave["file.mx", symbol]` saves everything a symbol means: its values of every
kind, attributes, options, default values, messages and usage. The second argument
can also be a context such as `` "MyPackage`" ``, or a list of symbols and contexts;
without it, every symbol defined in the session is saved and the result is `True`.
Restore the definitions with `Get`.

**Loading adds.** A restored rule replaces one with the same left-hand side and
leaves the others; attributes are added; options and messages are replaced. Use
`ClearAll` first for an exact copy. A `Protected` symbol is restored all the same, a
`Locked` one is left alone with `Get::locked`.

**Packages.** A package's private context is saved only when it is named too:
`` DumpSave["p.mx", {"MyPackage`", "MyPackage`Private`"}] ``. Loading the file puts the
named contexts on `$Packages` and `$ContextPath`.

To save a *value* rather than definitions, use `Export["file.mx", expr]`. Loading a
definitions file installs code, so load only files you trust. The tutorial *Saving
expressions and definitions* goes through all of this.
