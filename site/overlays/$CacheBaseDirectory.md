### Worked examples

```mathematica
In[1]:= StringQ[$CacheBaseDirectory]  (* a full directory name, as a string *)
In[2]:= $CacheBaseDirectory === $UserBaseDirectory  (* caches are kept apart from settings and packages *)
In[3]:= file = FileNameJoin[{$CacheBaseDirectory, "primes.mx"}]; {FileBaseName[file], FileExtension[file]}  (* build the name of a cache file *)
In[4]:= Attributes[$CacheBaseDirectory]  (* the value cannot be assigned; set MATHILDA_CACHE before starting instead *)
```

### Notes

`$CacheBaseDirectory` is the per-user place for data that can be thrown away and computed
again:

| System | Value |
|---|---|
| macOS | `~/Library/Caches/Mathilda` |
| other Unix | `$XDG_CACHE_HOME/Mathilda`, else `~/.cache/Mathilda` |
| Windows | `%LOCALAPPDATA%\Mathilda` |

The environment variable `MATHILDA_CACHE`, read at startup, replaces all of these. Mathilda
does not create the directory; call `CreateDirectory` before writing to it. For files that
only matter during one session use `$TemporaryDirectory`.
