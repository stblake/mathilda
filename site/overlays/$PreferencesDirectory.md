### Worked examples

```mathematica
In[1]:= StringQ[$PreferencesDirectory]  (* a string *)
```

```mathematica
In[1]:= $PreferencesDirectory === $UserBaseDirectory  (* the same directory as the per-user base *)
```

```mathematica
In[1]:= StringStartsQ[$PreferencesDirectory, $HomeDirectory]  (* it lives under the home directory *)
```

```mathematica
In[1]:= Attributes[$PreferencesDirectory]  (* the variable is Protected *)
```

### Notes

- `$PreferencesDirectory` equals `$UserBaseDirectory`: `~/Library/Mathilda` on macOS, `~/.Mathilda` on Unix, `%APPDATA%\Mathilda` on Windows.
- Setting `MATHILDA_USERBASE` before startup moves both variables.
- Attributes: `Protected`.
