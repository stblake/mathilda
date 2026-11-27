### Worked examples

```mathematica
In[1]:= StringQ[$UserDocumentsDirectory]  (* a string *)
```

```mathematica
In[1]:= DirectoryQ[$UserDocumentsDirectory]  (* here it names an existing directory *)
```

```mathematica
In[1]:= MemberQ[{$HomeDirectory, FileNameJoin[{$HomeDirectory, "Documents"}]}, $UserDocumentsDirectory] || Environment["XDG_DOCUMENTS_DIR"] =!= $Failed  (* home/Documents, the home directory, or the XDG setting *)
```

```mathematica
In[1]:= Attributes[$UserDocumentsDirectory]  (* the variable is Protected *)
```

### Notes

- The value is `XDG_DOCUMENTS_DIR` when set (Linux and Unix only), else `~/Documents` when that directory exists, else `$HomeDirectory`.
- Because of the fallback, the value names an existing directory unless `XDG_DOCUMENTS_DIR` points somewhere that does not exist.
- Attributes: `Protected`.
