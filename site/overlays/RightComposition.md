### Worked examples

```mathematica
In[1]:= RightComposition[f, g, h][x]  (* The first function is applied first *)
In[2]:= (f /* g)[x, y]  (* Infix form; the first function gets all the arguments *)
In[3]:= (Range /* Total)[10]  (* Make a list, then add it up *)
In[4]:= Map[ToString /* StringLength, {1, 22, 333}]  (* The number of digits *)
In[5]:= RightComposition[f, Identity, g]  (* Identity is dropped *)
In[6]:= RightComposition[f, InverseFunction[f]]  (* A function and its inverse cancel *)
In[7]:= {(f @* g)[x], (f /* g)[x]}  (* The opposite order to Composition *)
In[8]:= clean = Sort /* DeleteDuplicates /* Reverse; clean[{3, 1, 3, 2, 1}]  (* A chain of steps with a name *)
In[9]:= InverseFunction[RightComposition[Exp, Sin]]  (* The inverses in reverse order *)
```

### Notes

`RightComposition[f1, ..., fn]`, or `f1 /* ... /* fn`, is the function that applies `f1` first and `fn` last.
It reads in the order of execution, like a pipeline. `Composition` is the same with the order
reversed. `RightComposition[]` is `Identity`.
