### Worked examples

```mathematica
In[1]:= Subfactorial[4]  (* Permutations of 4 objects with none in its own place *)
In[2]:= Table[Subfactorial[n], {n, 0, 8}]
In[3]:= Count[Permutations[{1, 2, 3, 4}], p_ /; And @@ MapThread[Unequal, {p, {1, 2, 3, 4}}]]  (* The same count by listing them *)
In[4]:= Subfactorial[10] == Round[10!/E]  (* The nearest integer to n!/E *)
In[5]:= N[Subfactorial[20]/20!, 15]  (* The chance that a shuffle moves every card tends to 1/E *)
In[6]:= Table[Binomial[6, k] Subfactorial[6 - k], {k, 0, 6}]  (* Permutations of 6 objects with exactly k fixed points *)
In[7]:= Total[Table[Binomial[6, k] Subfactorial[6 - k], {k, 0, 6}]] == 6!
In[8]:= Subfactorial[30]  (* Exact beyond 64 bits *)
In[9]:= Subfactorial[{5, 10}]  (* Threads over lists *)
In[10]:= Subfactorial[-1]  (* Defined for nonnegative integers only, so this stays as it is *)
```

### Notes

- `Subfactorial[n]` is the number of derangements of `n` objects: permutations that leave no object in its place. `Subfactorial[0]` is 1, because the empty permutation has no fixed point.
- A negative, non-integer or symbolic argument stays unevaluated.
- See also `Factorial`, `Permutations`, `CatalanNumber`.
