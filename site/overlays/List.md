### Worked examples

```mathematica
In[1]:= FullForm[{p, q, r}]  (* braces are syntax for List *)
In[2]:= Head[{1, 2, 3}]
In[3]:= List[1, 2, 3] === {1, 2, 3}  (* the long form and the brace form are identical *)
In[4]:= {1, 2, 3} + {10, 20, 30}  (* arithmetic functions are Listable and work element by element *)
In[5]:= {{1, 2}, {3, 4}}[[2, 1]]  (* a matrix is a list of rows *)
In[6]:= {u, v} = {1, 2}; u + v  (* assigning to several symbols at once *)
In[7]:= List @@ (p + q + r)  (* replacing the head of an expression by List collects its parts *)
In[8]:= {1, Sequence[2, 3], Nothing, 4}  (* Sequence is spliced in and Nothing disappears *)
In[9]:= MatchQ[{1, 2}, {__Integer}]  (* a list pattern *)
```

### Notes

`List[e1, e2, ...]`, written `{e1, e2, ...}`, is the general ordered container.
Vectors are lists of numbers, matrices are lists of equally long rows, and `{}` is the
empty list. Lists also serve as argument groups, as in `Table[f, {i, 1, 10}]` or
`Solve[eqns, {x, y}]`.

- The elements are evaluated and keep their order: `{3, 1, 2}` is not sorted.
- Elements may be of any kind and may be lists themselves, of any lengths.
- `List` has the attributes `Locked` and `Protected`; neither changes how a list is evaluated.
- Common operations: `Part`, `Take`, `Drop`, `Join`, `Append`, `Map`, `Select`, `Sort`, `Length`, `Flatten`.
