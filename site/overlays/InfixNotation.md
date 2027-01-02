### Worked examples

```mathematica
In[1]:= InfixNotation["⊕", xor]; xor[a, b]  (* Display a function of two arguments with an operator *)
In[2]:= FullForm[a ⊕ b]  (* The operator is read as the function *)
In[3]:= xor[a_Integer, b_Integer] := BitXor[a, b]; 12 ⊕ 10  (* With a definition it computes *)
In[4]:= FullForm[p ⊕ q ⊕ r]  (* Repeated use is grouped from the left *)
In[5]:= InfixNotation["⊗", tensor]; tensor[a_, b_ + c_] := tensor[a, b] + tensor[a, c]; tensor[u, v + w]  (* A product that distributes over sums *)
In[6]:= (u + v) ⊗ (x + y)  (* Typed with the operator *)
In[7]:= 2 + u ⊗ v  (* It binds more tightly than the sum *)
In[8]:= xor[a, b, c]  (* Only calls with two arguments are displayed with the operator *)
In[9]:= InfixNotation["+", plus]  (* Ordinary operators cannot be redefined: a message and $Failed *)
```

### Notes

`InfixNotation["op", f]` makes `a op b` stand for `f[a, b]` in input and output. The operator must be one of the infix characters that Mathilda already knows
without a fixed meaning, such as `⊕`, `⊗`, `⊙` or `∘`. Its precedence and grouping stay the same. Without a declaration, `a ⊕ b` is
`CirclePlus[a, b]`.

One operator can stand for one function at a time; a second declaration gives `InfixNotation::conflict`. The declaration lasts for the session, or until the end of a
`Block` in which it was made. `RemoveInfixNotation` removes it. For other forms, such as brackets, use `Notation`.
