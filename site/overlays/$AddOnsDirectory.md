### Worked examples

```mathematica
In[1]:= StringQ[$AddOnsDirectory]  (* a full directory name, as a string *)
In[2]:= $AddOnsDirectory === $BaseDirectory  (* the system-wide add-on tree is the base directory itself *)
In[3]:= MemberQ[$Path, $AddOnsDirectory]  (* so Get and Needs search it *)
In[4]:= MemberQ[$Path, FileNameJoin[{$AddOnsDirectory, "Applications"}]]  (* packages for all users go in its Applications folder *)
In[5]:= {$AddOnsDirectory === $UserAddOnsDirectory, Attributes[$AddOnsDirectory]}  (* the per-user directory is a different one *)
```

### Notes

`$AddOnsDirectory` is where add-ons for every user of the machine are kept. It always has
the value of `$BaseDirectory`: `/Library/Mathilda` on macOS, `/usr/share/Mathilda` on other
Unix systems, `%PROGRAMDATA%\Mathilda` on Windows. The environment variable
`MATHILDA_BASE`, read at startup, replaces it.

Writing there usually needs administrator rights. For your own packages use
`$UserAddOnsDirectory`. The directory may not exist; test with `DirectoryQ`.
