### Worked examples

```mathematica
In[1]:= StringQ[$UserBaseDirectory]  (* a string *)
```

```mathematica
In[1]:= StringStartsQ[$UserBaseDirectory, $HomeDirectory]  (* it lives under the home directory *)
```

```mathematica
In[1]:= StringContainsQ[FileNameTake[$UserBaseDirectory], "Mathilda"]  (* the last component names the product (Mathilda or .Mathilda) *)
```

```mathematica
In[1]:= $UserBaseDirectory === $PreferencesDirectory  (* preferences share the per-user base directory *)
```

```mathematica
In[1]:= Attributes[$UserBaseDirectory]  (* the variable is Protected *)
```

### Notes

- The per-user counterpart of `$BaseDirectory`: `~/Library/Mathilda` on macOS, `~/.Mathilda` on Linux and Unix, `%APPDATA%\Mathilda` on Windows.
- The `MATHILDA_USERBASE` environment variable replaces it, and moves `$PreferencesDirectory` with it.
- It is unset when there is no home directory. The directory need not exist.
- Attributes: `Protected`.
