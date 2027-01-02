### Worked examples

```mathematica
In[1]:= PositionIndex[{a, b, a, c, b, a}]  (* each value -> the positions it occurs at *)
```

```mathematica
In[2]:= PositionIndex[{a, b, a}][a]  (* Look up the positions of one value *)
In[3]:= PositionIndex[<|x -> 1, y -> 2, z -> 1|>]  (* For an association: the keys that hold each value *)
In[4]:= PositionIndex[Characters["banana"]]
In[5]:= Select[PositionIndex[{3, 1, 4, 1, 5, 9, 3}], Length[#] > 1 &]  (* The repeated elements and where they are *)
In[6]:= Map[Length, PositionIndex[{a, b, a}]] === Counts[{a, b, a}]
In[7]:= PositionIndex[Mod[2^Range[8], 7]]  (* The period of a sequence shows in the positions *)
In[8]:= PositionIndex[{1, 1.}]  (* Exact and approximate numbers are different *)
In[9]:= PositionIndex[{}]
```

### Notes

The result maps each distinct element to the sorted list of 1-based positions where
it appears, in first-appearance order of the values. It is the inverse view of a list
and runs in one O(n) hash pass. `PositionIndex[assoc]` instead maps each distinct
value to the list of keys that hold it.
