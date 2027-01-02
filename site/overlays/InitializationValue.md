### Worked examples

```mathematica
In[1]:= InitializationValue[$RecursionLimit]  (* nothing has been saved yet *)
In[2]:= InitializationValue[$RecursionLimit] = 4096  (* save a value for every later session *)
In[3]:= InitializationValue[$RecursionLimit]  (* read the saved value back *)
In[4]:= $RecursionLimit === 4096  (* the running session keeps its own value *)
In[5]:= InitializationValue["$MaxExtraPrecision"] = 200; InitializationValue[$MaxExtraPrecision]  (* the name can be given as a string *)
In[6]:= ReadList[FileNameJoin[{$UserBaseDirectory, "Kernel", "settings.m"}], String][[-2 ;;]]  (* the settings are kept as plain assignments *)
In[7]:= InitializationValue[$RecursionLimit] = 5; InitializationValue[$RecursionLimit]  (* an invalid value is refused and the old one stays *)
In[8]:= Quiet[InitializationValue[$Path]]  (* only five variables can be saved *)
In[9]:= InitializationValue[$RecursionLimit] =.; InitializationValue[$RecursionLimit]  (* remove a saved value *)
In[10]:= InitializationValue[$MaxExtraPrecision] =.; Quiet[InitializationValue[$MaxExtraPrecision] =.]  (* removing it a second time fails *)
```

### Notes

The settings that can be saved, and the values each accepts:

| Setting | Accepted values |
|---|---|
| `$AllowInternet` | `True`, `False` |
| `$AutoArrayPacking` | `True`, `False` |
| `$AutoCompilation` | `True`, `False` |
| `$MaxExtraPrecision` | a non-negative integer or `Infinity` |
| `$RecursionLimit` | an integer that is at least 20 |

They are kept in `Kernel/settings.m` of `$UserBaseDirectory` and read at every start, before
your `init.m`. The file is rewritten on each change, so put your own code in `init.m`; a file
that contains anything but settings is left alone and reported with
`InitializationValue::badfile`. Two environment variables win over the saved value for one
run: `MATHILDA_NO_PACK` and `MATHILDA_NO_AUTOCOMPILE`.

To change the running session, assign the variable itself.
