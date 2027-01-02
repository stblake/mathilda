### Worked examples

```mathematica
In[1]:= StringQ[$UserBasePacletsDirectory]  (* a full directory name, as a string *)
In[2]:= DirectoryName[$UserBasePacletsDirectory] === $UserBaseDirectory <> $PathnameSeparator  (* it lies directly in the per-user base directory *)
In[3]:= Last[FileNameSplit[$UserBasePacletsDirectory]]  (* the folder name *)
In[4]:= $UserBasePacletsDirectory === $BasePacletsDirectory  (* the system-wide paclet directory is a different one *)
In[5]:= Attributes[$UserBasePacletsDirectory]  (* fixed for the session *)
```

### Notes

`$UserBasePacletsDirectory` names the per-user place for installed paclets, the `Paclets`
folder of `$UserBaseDirectory`. Mathilda has no paclet manager, so nothing is installed there
or loaded from there by itself; the variable only supplies the conventional name. Your own
packages belong in the `Applications` folder of `$UserBaseDirectory`, which is on `$Path`.

`MATHILDA_USERBASE`, read at startup, moves it together with `$UserBaseDirectory`.
