### Worked examples

```mathematica
In[1]:= Attributes[Plus]  (* The attributes of addition *)
In[2]:= Attributes[Sin]  (* A numeric function that threads over lists *)
In[3]:= Attributes[Hold]  (* A head that does not evaluate its arguments *)
In[4]:= Attributes["Table"]  (* The name can be given as a string *)
In[5]:= Attributes[{Sqrt, If}]  (* Several symbols at once *)
In[6]:= Attributes[g]  (* A new symbol has none *)
In[7]:= Attributes[g] = {Flat, Orderless}; g[c, g[a, b]]  (* Assigning replaces the whole set; g is now associative and commutative *)
In[8]:= Attributes[g] = {}; g[c, g[a, b]]  (* Without attributes nothing is rearranged *)
In[9]:= MemberQ[Attributes[#], Listable] & /@ {Abs, Length}  (* Does a function thread over lists? *)
```

### Notes

`Attributes[s]` gives the list of attributes of the symbol `s` in alphabetical order. The symbol
is not evaluated first. The list decides how the evaluator treats `s[...]`:

| attributes | effect |
|---|---|
| `HoldFirst`, `HoldRest`, `HoldAll`, `HoldAllComplete` | which arguments are left unevaluated |
| `Flat`, `Orderless`, `OneIdentity` | associativity, commutativity, and how patterns see a single argument |
| `Listable` | the function is applied to each element of a list |
| `SequenceHold` | `Sequence` objects in the arguments are not spliced |
| `NHoldAll`, `NHoldFirst`, `NHoldRest` | arguments that `N` leaves alone |
| `NumericFunction`, `Constant` | the value is numeric for numeric arguments; the symbol is a constant |
| `Protected`, `Locked`, `ReadProtected` | protection of values, of attributes, and of the displayed definition |
| `Temporary` | a local symbol made by `Module` |

`Attributes[s] = {...}` replaces the set. `SetAttributes` adds to it and `ClearAttributes`
removes from it.
