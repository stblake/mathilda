### Worked examples

```mathematica
In[1]:= IntegerQ[$ProcessorCount] && $ProcessorCount >= 1  (* a positive integer; the actual count depends on the machine *)
```

```mathematica
In[1]:= Attributes[$ProcessorCount]  (* fixed for the session *)
```

```mathematica
In[1]:= $ProcessorCount >= $KernelCount  (* processors are counted even though no subkernels run *)
```

### Notes

- `$ProcessorCount` is the number of logical processors online, read once at startup by `meminfo_processor_count` and never less than 1. It counts hardware threads, not physical cores, which is how Mathilda's own threaded kernels size their thread pools.
- It is `Protected`. Its value differs between machines, so test it rather than printing it.
- It is unrelated to `$KernelCount`, which is always `0`.
