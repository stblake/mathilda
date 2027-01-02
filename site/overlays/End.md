### Worked examples

```mathematica
In[1]:= Begin["Work`"]  (* Opens a context; the value is its name *)
In[2]:= width = 5; $Context  (* The new symbol width belongs to it *)
In[3]:= End[]  (* Closes it and gives its name *)
In[4]:= {$Context, width, Work`width}  (* Outside, the short name is another symbol without a value *)
In[5]:= Begin["A1`"]; Begin["`B1`"]; $Context  (* A name that begins with a backquote is added to the current context *)
In[6]:= {End[], $Context, End[], $Context}  (* Each End closes the one opened last *)
In[7]:= Quiet[Check[End[], "nothing open"]]  (* Without an open context End::noctx is issued *)
In[8]:= Quiet[End[]]
In[9]:= Attributes[End]
```

### Notes

- `End[]` closes the context opened by the last `Begin` and returns its name. `$Context` and `$ContextPath` are what they were before.
- Symbols made in the closed context remain. Outside they are reached by the full name, here ``Work`width``.
- `Begin` does not change `$ContextPath`, so the short names of the closed context are not found afterwards. `EndPackage` is different: it adds the context to the path.
- Symbols are created when an input is read. In ``Begin["Work`"]; width = 5`` on one line, `width` is created before `Begin` is evaluated and so belongs to the outer context.
- Attributes: `Protected`.
