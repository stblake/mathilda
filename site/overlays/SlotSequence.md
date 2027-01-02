### Worked examples

```mathematica
In[1]:= f[##, x] &[a, b]  (* All arguments are inserted as a sequence *)
In[2]:= f[##2] &[a, b, c]  (* All arguments from the second on *)
In[3]:= {Length[{##}], Total[{##}]} &[5, 6, 7]  (* A function with any number of arguments *)
In[4]:= Apply[{##2, #1} &, {1, 2, 3}]  (* Moving the first element to the end *)
In[5]:= {f[##] &[], f[##3] &[a, b]}  (* The sequence can be empty *)
In[6]:= Table[If[OddQ[i], i, ## &[]], {i, 6}]  (* The function with the body ## returns an empty sequence, so nothing is inserted *)
In[7]:= Sort[{3, 1, 2}, Greater[##] &]  (* Passing all arguments on *)
In[8]:= Hold[##] &[1 + 1, 2]  (* The arguments are evaluated before they are inserted *)
In[9]:= traced[g_] := Function[AppendTo[calls, {##}]; g[##]]; calls = {}; traced[Plus][1, 2, 3]; calls  (* A wrapper for a function with an unknown number of arguments *)
In[10]:= FullForm[f[##] &]
In[11]:= Attributes[SlotSequence]
```

### Notes

- `##` is all the arguments of a pure function and `##n` all from the n-th on. They are put in place as a `Sequence`, so `{##}` is the list of arguments.
- `##n` is empty if there are exactly `n - 1` arguments.
- As with `#`, the sequence belongs to the innermost `&` around it.
- Attributes: `NHoldAll`, `Protected`.
