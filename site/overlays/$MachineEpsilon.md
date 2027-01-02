### Worked examples

```mathematica
In[1]:= $MachineEpsilon  (* The gap between 1. and the next machine number *)
In[2]:= $MachineEpsilon == 2^-52  (* Exactly two to the power -52 *)
In[3]:= (1. + $MachineEpsilon) - 1.  (* The sum is a different number from 1. *)
In[4]:= (1. + $MachineEpsilon/4) - 1.  (* A smaller term is rounded away *)
In[5]:= eps = 1.; While[(1. + eps/2) - 1. > 0, eps = eps/2]; eps  (* Found by halving until the sum no longer changes *)
In[6]:= Log[2, $MachineEpsilon]  (* A double has 52 stored fraction bits *)
```

### Notes

`$MachineEpsilon` is the distance from `1.` to the next larger machine number, `2^-52`. It
is the natural unit for rounding errors in machine arithmetic: one rounded operation has a
relative error of at most half of it. A tolerance for comparing two computed values is
usually a small multiple of `$MachineEpsilon` times their size.

The symbol is `Protected`. It describes machine numbers only; an arbitrary-precision
number has an error set by its own `Precision`.
