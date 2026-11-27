### Worked examples

```mathematica
In[1]:= {ArcSec[1], ArcSec[-1], ArcSec[2], ArcSec[Sqrt[2]], ArcSec[2/Sqrt[3]], ArcSec[0], ArcSec[Infinity]}  (* exact values from the Sec table *)
```

```mathematica
In[1]:= ArcSec[-x]  (* the reflection Pi - ArcSec[x] *)
```

```mathematica
In[1]:= N[ArcSec[3], 30]  (* equals ArcCos[1/3] *)
```

```mathematica
In[1]:= ArcSec[{-2., 1., 2., 0.5, -0.5}]  (* real for |x| >= 1, complex inside (-1, 1) *)
```

```mathematica
In[1]:= ArcSec[1. + 1. I]  (* a complex argument *)
```

```mathematica
In[1]:= D[ArcSec[x], x]  (* the derivative *)
```

### Notes

- `ArcSec[z]` is `ArcCos[1/z]`. It is real for real `|x| >= 1`, with values in `[0, Pi]`. On `(0, 1)` it is purely imaginary (`ArcSec[0.5]` is `1.31696 I`), and on `(-1, 0)` its real part is `Pi`.
- It is neither even nor odd: `ArcSec[-x]` is rewritten to `Pi - ArcSec[x]`.
- Exact values come from inverting the `Sec` table (`ArcSec[2] = Pi/3`, `ArcSec[2/Sqrt[3]] = Pi/6`). `ArcSec[0]` is `ComplexInfinity`, and every infinity gives `Pi/2`.
- At arbitrary precision a real `|x| >= 1` is computed without forming `1/x`, so accuracy is kept next to `x = +-1`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
