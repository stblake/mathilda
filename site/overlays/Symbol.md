### Worked examples

```mathematica
In[1]:= Symbol["x"]  (* The symbol with a given name *)
In[2]:= Table[Symbol["a" <> ToString[i]], {i, 4}]  (* Make a series of variables *)
In[3]:= x1 = 10; Symbol["x1"] + 1  (* The symbol evaluates as usual *)
In[4]:= Head[y]  (* The head of every symbol *)
In[5]:= Cases[a + 2 b + f[c], _Symbol, Infinity]  (* As a pattern: all symbols in an expression *)
In[6]:= Union[Cases[x^2 + y Sin[z] + x, _Symbol, Infinity]]  (* The variables of an expression, without repetition *)
In[7]:= kind[_Symbol] := "symbol"; kind[_] := "other"; {kind[t], kind[3], kind[t + 1]}  (* In a definition *)
In[8]:= Symbol["geometry`area"]  (* A name with a context *)
In[9]:= Check[Symbol["2x"], "not a name"]  (* A string that is not a valid name gives a message *)
```

### Notes

`Symbol["name"]` gives the symbol with that name and creates it if necessary. A name consists of letters, digits
and `$` and does not start with a digit. Without a context, the name is looked up in `$Context` and
`$ContextPath`, as for typed input. `SymbolName` is the opposite conversion.

`Symbol` is also the head of all symbols, so `_Symbol` matches any symbol. For numbered variables,
indexed objects such as `a[1]` are usually simpler than generated names.
