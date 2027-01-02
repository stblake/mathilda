### Worked examples

```mathematica
In[1]:= f = Compile[{{x, _Real}}, x^2 + 2.5 x + 1]; CompilePrint[f]  (* The listing goes to the terminal and the value is Null; the text is shown in the notes *)
In[2]:= {f[2.], CompilePrint[f] === Null}  (* The compiled function is not changed *)
In[3]:= CompilePrint[Compile[{{v, _Real, 1}}, Total[v^2]]]  (* The argument is evaluated, so Compile can be written inside *)
In[4]:= g = Compile[{{x, _Real}}, Integrate[x, x]]; CompilePrint[g]  (* A body without a compiled form: the reason is printed *)
In[5]:= "Reason" /. CompileDiagnostics[{{x, _Real}}, Integrate[x, x]]  (* The same reason as a value *)
In[6]:= "Instructions" /. CompileDiagnostics[{{x, _Real}}, x^2 + 2.5 x + 1]  (* The number of lines that the listing of f has *)
In[7]:= CompilePrint[42]  (* Anything that is not a compiled function stays unevaluated *)
In[8]:= Attributes[CompilePrint]  (* No HoldAll here, unlike Compile *)
```

### Notes

- `CompilePrint[cf]` prints the program of a compiled function: the signature, the register of each argument, the sizes of the register banks, and one line for each instruction with its operands and a readable form. It returns `Null`.
- The listing for `f` above:

```text
Signature   CompiledFunction[{x : Real}, x^2 + 2.5 x + 1]
Arguments   1
              R0   : Real         x
Result      R1 : Real
Registers   3 scalar, 0 array, 0 tile   (frame 3 slots)
Program     5 instructions, 0 CSE, all-Real fast path

    0  POWI_R     R1, R0, 2                       R1 = R0^2
    1  MUL_RK     R2, R0, 2.5                     R2 = R0 * 2.5
    2  ADD_R      R1, R1, R2                      R1 = R1 + R2
    3  ADD_RK     R1, R1, 1                       R1 = R1 + 1
    4  RET        R1                              return R1
```

- `CompileDiagnostics` says whether a body compiles and how many instructions it needs; `CompilePrint` shows which instructions those are.
- Attributes: `Protected`.
