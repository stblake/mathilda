### Worked examples

```mathematica
In[1]:= LeafCount[x + y]  (* The head Plus and two symbols *)
In[2]:= LeafCount[a + b^2 + Sin[c d]]  (* Heads and atoms, at every level *)
In[3]:= LeafCount[1/2]  (* A rational counts as Rational[1, 2] *)
In[4]:= LeafCount[{1, 2, 3}]  (* The head List counts too *)
In[5]:= LeafCount[{1, 2, 3}, Heads -> False]  (* Count without heads *)
In[6]:= LeafCount[Expand[(1 + x)^10]]  (* Expansion makes an expression larger *)
In[7]:= Map[LeafCount, {(x^2 - 1)/(x - 1), Simplify[(x^2 - 1)/(x - 1)]}]  (* Simplification makes it smaller *)
In[8]:= First[SortBy[{Sin[x]^2 + Cos[x]^2, 1, 2 x/(2 x)^0}, LeafCount]]  (* The smallest of several forms *)
In[9]:= Simplify[(x - 1)^2 - x^2, ComplexityFunction -> LeafCount]  (* As the measure that Simplify minimises *)
```

### Options

| option | default | meaning |
|---|---|---|
| `Heads` | `True` | `True`: the heads of expressions are counted; `False`: only the arguments |

### Notes

`LeafCount[expr]` gives the number of atoms in `expr`, heads included. It is a simple measure of the
size of an expression, independent of how the expression is stored. The size of a number does
not matter: `10^100` is one leaf. `ByteCount` measures memory instead.
