### Worked examples

```mathematica
In[1]:= StringQ[$UserAddOnsDirectory]  (* a full directory name, as a string *)
In[2]:= $UserAddOnsDirectory === $UserBaseDirectory  (* the same place under its add-on name *)
In[3]:= apps = FileNameJoin[{$UserAddOnsDirectory, "Applications"}]; FileNameTake[apps]  (* the folder to put your own packages in *)
In[4]:= First /@ {Position[$Path, $UserAddOnsDirectory], Position[$Path, $AddOnsDirectory]}  (* your directory is searched before the system-wide one *)
In[5]:= MemberQ[$Path, apps]  (* a package placed there is found by Needs without a path *)
```

### Notes

`$UserAddOnsDirectory` is the per-user place for packages and add-ons. It always has the
value of `$UserBaseDirectory`: `~/Library/Mathilda` on macOS, `~/.Mathilda` on other Unix
systems, `%APPDATA%\Mathilda` on Windows. The environment variable `MATHILDA_USERBASE`,
read at startup, replaces it.

Its `Applications` folder is on `$Path`, ahead of the system-wide one, so your own copy of a
package is found first. Without a home directory the variable has no value.
