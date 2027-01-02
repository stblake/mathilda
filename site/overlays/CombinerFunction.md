### Worked examples

```mathematica
In[1]:= StringTemplate["a`1`b"]["X"]  (* the default, StringJoin, makes one string *)
In[2]:= StringTemplate["a`1`b", CombinerFunction -> Identity]["X"]  (* keep the list of pieces *)
In[3]:= StringTemplate["`1``2``3`", CombinerFunction -> (StringRiffle[#, ", "] &)]["x", "y", "z"]  (* put a separator between them *)
In[4]:= StringTemplate["`first` `last`", CombinerFunction -> (ToUpperCase[StringJoin[#]] &)][<|"first" -> "Ann", "last" -> "Lee"|>]  (* finish the text *)
In[5]:= TemplateObject[{TemplateSlot[1], TemplateSlot[2]}, CombinerFunction -> Total][3, 4]  (* pieces that are not text *)
```

### Notes

`CombinerFunction` is an option of `StringTemplate` and `TemplateObject`. Its value is a function. It
is applied once, to the list of all pieces after the slots have been filled: the literal texts and
the inserted values, in order.

`StringTemplate` uses `StringJoin` unless told otherwise. In a `TemplateObject` written without the
option there is no combiner, and the list itself is returned. What each value looks like is decided
earlier, by `InsertionFunction`.
