### Worked examples

```mathematica
In[1]:= Options[RunProcess, ProcessEnvironment]  (* the default is Mathilda's own environment *)
In[2]:= RunProcess[{"echo", "hi"}, "StandardOutput", ProcessEnvironment -> <|"PATH" -> "/bin", "LANG" -> "C"|>]  (* an association from names to values *)
In[3]:= RunProcess[{"echo", "hi"}, "StandardOutput", ProcessEnvironment -> {"PATH" -> "/bin"}]  (* a list of rules does the same *)
In[4]:= Quiet[RunProcess[{"echo", "hi"}, "StandardOutput", ProcessEnvironment -> <|"LANG" -> "C"|>]]  (* without PATH the program is not found *)
In[5]:= RunProcess[{"/bin/echo", "hi"}, "StandardOutput", ProcessEnvironment -> <||>]  (* its full name works even in an empty environment *)
In[6]:= RunProcess[{"echo", "hi"}, "ExitCode", ProcessEnvironment -> <|"PATH" -> Environment["PATH"], "MODE" -> "test"|>]  (* keep PATH and add a variable *)
In[7]:= Quiet[RunProcess[{"/bin/echo"}, "ExitCode", ProcessEnvironment -> <|"N" -> 5|>]]  (* names and values must be strings *)
```

### Notes

`ProcessEnvironment` is an option of `RunProcess`. It gives the environment variables that the
program sees.

| Value | Meaning |
|---|---|
| `Inherited` (default) | the environment of Mathilda |
| an association from names to values | exactly these variables and no others |
| a list of rules from names to values | the same; of two rules for one name the last counts |

The value replaces the environment, it does not add to it. The program is searched for in the
new `PATH`, so give `PATH` too or the full name of the program. An invalid value gives
`RunProcess::invldenv` and `$Failed`.
