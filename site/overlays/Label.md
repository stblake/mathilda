### Worked examples

```mathematica
In[1]:= k = 1; Label[again]; k = 2 k; If[k < 100, Goto[again]]; k  (* A loop made of a label and a jump back to it *)
In[2]:= {Label[here]}  (* Reached in the normal flow a label does nothing and gives Null *)
In[3]:= Module[{n = 10}, If[n > 5, Goto[end]]; n = 0; Label[end]; n]  (* A jump forwards skips the statements in between *)
In[4]:= gcd[m_, n_] := Module[{a = m, b = n}, Label[top]; If[b == 0, Goto[done]]; {a, b} = {b, Mod[a, b]}; Goto[top]; Label[done]; a]; gcd[48, 36]  (* Two labels: the algorithm of Euclid *)
In[5]:= sign[x_] := (If[x < 0, Goto["neg"]]; Return["not negative"]; Label["neg"]; "negative"); {sign[2], sign[-2]}  (* Any expression can be a tag *)
In[6]:= c = 0; Label[1]; c++; Goto[If[c < 3, 1, 2]]; Label[2]; c  (* The tag of Goto is evaluated, so it can be computed *)
In[7]:= t = 0; (t++; If[t < 4, (Goto[out]; t = 50)]; t = 99); Label[out]; t  (* A jump may leave an inner sequence for a label of the outer one *)
In[8]:= Quiet[Goto[nowhere]]  (* A jump without a matching label stays as it is, with the message Goto::nolabel *)
In[9]:= NestWhile[2 # &, 1, # < 100 &]  (* The first example without a jump *)
In[10]:= Attributes[Label]
```

### Notes

- `Label[tag]` marks a place for `Goto[tag]`. It must stand as a separate statement in a sequence `e1; e2; ...`.
- `Goto` looks for the label in the sequence in which it is evaluated and then in the enclosing ones. It cannot jump into an inner sequence.
- Tags are compared as expressions. Symbols, strings and integers are the usual choice.
- `While`, `Do` and `NestWhile` express most loops more clearly.
- Attributes: `Protected`.
