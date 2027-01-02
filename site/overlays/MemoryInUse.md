### Worked examples

```mathematica
In[1]:= IntegerQ[MemoryInUse[]]  (* A number of bytes *)
In[2]:= MemoryInUse[] > 10^6  (* The program itself needs some megabytes *)
In[3]:= MemoryInUse[] < $SystemMemory  (* Compared with the memory of the computer *)
In[4]:= before = MemoryInUse[]; data = N[Range[10^7]]; MemoryInUse[] - before > 5 10^7  (* Ten million machine numbers need 80 million bytes *)
In[5]:= ByteCount[data]  (* The size of this one expression *)
In[6]:= MemoryInUse[] <= 2 MaxMemoryUsed[]  (* The peak is reported by MaxMemoryUsed *)
In[7]:= mb[] := Round[MemoryInUse[]/2.^20]; Head[mb[]]  (* A function that reports megabytes *)
In[8]:= MemoryInUse[1]  (* No argument is accepted, so this stays as it is *)
```

### Notes

`MemoryInUse[]` gives the number of bytes of physical memory that the Mathilda process occupies now. It is the figure that system monitors show
and includes the program, its libraries and memory that is kept for reuse. It changes from run to run, so the examples show
comparisons and not the number.

The value may stay the same after data is deleted, because freed memory is not always returned to the operating system. To measure one
expression use `ByteCount`; to limit a computation use `MemoryConstrained`.
