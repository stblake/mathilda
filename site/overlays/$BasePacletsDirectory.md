### Worked examples

```mathematica
In[1]:= StringQ[$BasePacletsDirectory]  (* a full directory name, as a string *)
In[2]:= FileNameTake[$BasePacletsDirectory]  (* its last component is always Paclets *)
In[3]:= $BasePacletsDirectory === FileNameJoin[{$BaseDirectory, "Paclets"}]  (* the Paclets folder of the base directory *)
In[4]:= MemberQ[$Path, $BasePacletsDirectory]  (* Get and Needs do not search it *)
```

### Notes

`$BasePacletsDirectory` names the system-wide place for installed paclets, the `Paclets`
folder of `$BaseDirectory`. Mathilda has no paclet manager: it does not create the folder,
look in it, or load anything from it. The variable is there so that code which builds a path
from it gets a sensible name. To load a package that lies there, add its directory to `$Path`
or give `Get` the full file name.

`MATHILDA_BASE`, read at startup, moves `$BaseDirectory` and so this directory too.
