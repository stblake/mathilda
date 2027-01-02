### Worked examples

```mathematica
In[1]:= #^2 &[5]  (* One slot, and & to make the function *)
In[2]:= ({#2, #1} &)[a, b, c]  (* Slots are numbered; arguments without a slot are ignored *)
In[3]:= Map[# + 1 &, {1, 2, 3}]
In[4]:= Select[Range[20], Mod[#, 7] == 1 &]
In[5]:= {#name, #"home town"} &[<|"name" -> "Ada", "home town" -> "London"|>]  (* A named slot takes an entry from an association *)
In[6]:= If[# <= 1, 1, # #0[# - 1]] &[5]  (* The slot #0 is the function itself, which allows recursion *)
In[7]:= Map[#^2 &, #] &[{1, 2, 3}]  (* A slot belongs to the innermost & around it *)
In[8]:= (Function[x, x + #] &)[10][1]  (* But a slot inside a function with a named parameter belongs to the outer & *)
In[9]:= Hold[#] &[1 + 1]  (* The argument is evaluated before it is inserted *)
In[10]:= Quiet[Check[#2 &[a], "no second argument"]]  (* A missing argument issues Function::slotn *)
In[11]:= {FullForm[# + #3 &], FullForm[#a &]}
In[12]:= Attributes[Slot]  (* NHoldAll keeps N from turning the number of a slot into a real *)
```

### Notes

- `#` or `#1` stands for the first argument of a pure function, `#n` for the n-th, and `#0` for the function.
- `#name` and `#"any string"` give the value with that key if the first argument is an association.
- `&` binds weakly: `# + 1 &` is the function `(# + 1) &`. In a rule such as `SameTest -> (# &)` parentheses are needed around the function.
- For nested functions that need both arguments use `Function[x, body]` for the outer one.
- Attributes: `NHoldAll`, `Protected`.
