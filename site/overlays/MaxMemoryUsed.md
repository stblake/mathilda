### Worked examples

```mathematica
In[1]:= IntegerQ[MaxMemoryUsed[]]  (* A number of bytes *)
In[2]:= MaxMemoryUsed[] > 10^6  (* The program itself needs some megabytes *)
In[3]:= m0 = MaxMemoryUsed[]; Total[N[Range[10^7]]]  (* Work that needs a large temporary list *)
In[4]:= MaxMemoryUsed[] > m0  (* The peak has risen, although the list is gone *)
In[5]:= m1 = MaxMemoryUsed[]; Total[Range[100]]; MaxMemoryUsed[] >= m1  (* It never goes down *)
In[6]:= MaxMemoryUsed[] < $SystemMemory  (* Compared with the memory of the computer *)
In[7]:= peak[] := Round[MaxMemoryUsed[]/2.^20]; Head[peak[]]  (* A function that reports megabytes *)
In[8]:= MaxMemoryUsed[1 + 1]  (* No argument is accepted, so this stays as it is, with the argument evaluated *)
```

### Notes

`MaxMemoryUsed[]` gives the largest number of bytes of physical memory that the Mathilda process has occupied since it was started. The
operating system keeps this record, so short peaks between two calls are included. It cannot be reset. The value changes from run to
run, so the examples show comparisons and not the number.

To find out how much one computation adds, compare the value before and after it in a fresh session. `MemoryInUse[]` gives the
current value; the two come from different system counters and can differ slightly.
