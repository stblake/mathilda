### Worked examples

```mathematica
In[1]:= Options[draw] = {"Size" -> 10, "Color" -> "black"}; draw[x_, OptionsPattern[]] := {x, OptionValue["Size"], OptionValue["Color"]}; draw[a]  (* No option given: the defaults are used *)
In[2]:= draw[a, "Size" -> 20]
In[3]:= draw[a, "Color" -> "red", "Size" -> 5]  (* In any order *)
In[4]:= draw[a, {"Size" -> 7}]  (* A list of options works as well *)
In[5]:= draw[a, "Size" -> 1, "Size" -> 2]  (* Of two equal options the first counts *)
In[6]:= draw[a, b]  (* An argument that is not an option does not match, so the call stays *)
In[7]:= SetOptions[draw, "Size" -> 12]; draw[a]  (* Changing a default *)
In[8]:= power[x_, OptionsPattern[{"Exponent" -> 2}]] := x^OptionValue["Exponent"]; {power[3], power[3, "Exponent" -> 4]}  (* Defaults written in the pattern itself *)
In[9]:= frame[x_, opts : OptionsPattern[]] := {"frame", draw[x, opts]}; frame[a, "Color" -> "blue"]  (* With a name the options can be passed on *)
In[10]:= MatchQ[{"a" -> 1, "b" :> 2}, {OptionsPattern[]}]
In[11]:= MatchQ[{}, {OptionsPattern[]}]
In[12]:= Attributes[OptionsPattern]
```

### Notes

- `OptionsPattern[]` matches a sequence of options: rules, delayed rules, or lists of them. The sequence may be empty.
- On the right-hand side `OptionValue["name"]` gives the value from the call, or else the default from `Options[f]`.
- `OptionsPattern[{name -> default, ...}]` and `OptionsPattern[g]` take the defaults from the list or from `Options[g]`.
- The names are not checked: an unknown option is matched and ignored.
- Attributes: `Protected`.
