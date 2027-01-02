### Worked examples

```mathematica
In[1]:= SymbolName[xyz]  (* The name as a string *)
In[2]:= SymbolName[Sin]  (* A builtin symbol *)
In[3]:= SymbolName[Global`foo]  (* The context is not part of the name *)
In[4]:= {Context[Sin], SymbolName[Sin]}  (* Context gives the other part *)
In[5]:= x = 5; SymbolName[Unevaluated[x]]  (* The name of a variable that has a value *)
In[6]:= Symbol[SymbolName[abc] <> "2"]  (* Derive one symbol from another *)
In[7]:= SetAttributes[show, HoldFirst]; show[v_] := SymbolName[Unevaluated[v]] <> " = " <> ToString[v]; rate = 3/2; show[rate]  (* Print a variable together with its name *)
In[8]:= SortBy[{beta, Alpha, gamma}, ToLowerCase @* SymbolName]  (* Sort symbols without regard to case *)
In[9]:= Check[SymbolName[a + b], "not a symbol"]  (* Only symbols have a name *)
```

### Notes

`SymbolName[s]` gives the name of the symbol `s` as a string, without its context. The argument is evaluated first, so
a symbol with a value must be protected with `Unevaluated`. `ToString[s]` may include the context when the
symbol is not visible on `$ContextPath`; `SymbolName` never does.
