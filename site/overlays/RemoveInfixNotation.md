### Worked examples

```mathematica
In[1]:= InfixNotation["⊕", xor]; xor[a, b]  (* An operator for a function *)
In[2]:= RemoveInfixNotation["⊕", xor]; xor[a, b]  (* The function is displayed in the ordinary way again *)
In[3]:= FullForm[a ⊕ b]  (* The operator has its original head again *)
In[4]:= InfixNotation["⊕", directSum]; directSum[U, V]  (* It is free for another function *)
In[5]:= RemoveInfixNotation["⊕", xor]  (* This pair is not declared: a message and $Failed *)
In[6]:= directSum[U, V]  (* So the declaration is still in force *)
In[7]:= RemoveInfixNotation["⊕", directSum]; {directSum[U, V], directSum[V, U]}  (* Removed *)
In[8]:= InfixNotation["⊗", t]; t[1, x_] := x; RemoveInfixNotation["⊗", t]; t[1, 5]  (* Definitions of the function are kept *)
```

### Notes

`RemoveInfixNotation["op", f]` undoes `InfixNotation["op", f]`. Both the operator and the function must be given, and they must match the declaration.
Afterwards the operator stands for its builtin head, such as `CirclePlus` for `⊕`. If there is no such declaration, the message
`RemoveInfixNotation::notdef` is given and the result is `$Failed`.

A declaration made inside `Block` ends with the block and need not be removed.
