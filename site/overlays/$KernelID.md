### Worked examples

```mathematica
In[1]:= $KernelID  (* the main kernel *)
```

```mathematica
In[1]:= $KernelID == 0  (* true in every Mathilda session *)
```

```mathematica
In[1]:= {$KernelID, $KernelCount}  (* the ID is 0 and there are no subkernels *)
```

```mathematica
In[1]:= Attributes[$KernelID]  (* a read-only system constant *)
```

### Notes

- `$KernelID` is `0`, the ID of the main kernel. Mathilda has no parallel subkernels, so no other value occurs.
- It is `Protected` and cannot be reassigned.
