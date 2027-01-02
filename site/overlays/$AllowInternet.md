### Worked examples

```mathematica
In[1]:= $AllowInternet  (* access is allowed by default *)
In[2]:= $AllowInternet = False; Quiet[Import["https://example.com/data.txt"]]  (* refused before any connection is opened *)
In[3]:= Check[Import["https://example.com/data.txt"], "offline", Import::nfurl]  (* the refusal is an ordinary message that Check can test for *)
In[4]:= Export["/tmp/mathilda_allowinternet.txt", "local"]; Import["/tmp/mathilda_allowinternet.txt"]  (* local files are not affected *)
In[5]:= $AllowInternet = True; Block[{$AllowInternet = False}, Quiet[Import["https://example.com/data.txt"]]]  (* Block switches it off for one evaluation *)
In[6]:= $AllowInternet  (* and the session's value is unchanged *)
In[7]:= ImportString["https://example.com", "Text"]  (* ImportString treats the address as data and never fetches it *)
```

### Notes

`$AllowInternet` controls the one place where Mathilda itself uses the network: `Import` of a
URL. Only the value `True` allows it; with anything else `Import` gives the message
`Import::nfurl` and `$Failed`.

- To switch it off in every later session, save the setting with
  `InitializationValue[$AllowInternet] = False`. If the settings file is damaged and its
  value cannot be read, the next session starts with `False`.
- It is not a sandbox. Programs started with `Run` or `RunProcess` can still use the network,
  and code can set the variable back to `True`.
