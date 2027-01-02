### Worked examples

```mathematica
In[1]:= PDEClassify[D[u[x, t], {t, 2}] == D[u[x, t], {x, 2}], u, {x, t}]  (* wave equation: B^2 - 4AC > 0 *)
```

```mathematica
In[1]:= PDEClassify[D[u[x, y], {x, 2}] + D[u[x, y], {y, 2}] == 0, u, {x, y}]  (* Laplace: discriminant < 0 *)
```

```mathematica
In[1]:= PDEClassify[D[u[x, t], t] == D[u[x, t], {x, 2}], u, {x, t}]  (* heat: discriminant = 0 *)
```

```mathematica
In[4]:= PDEClassify[D[u[x, y], {x, 2}] + 3 D[u[x, y], x, y] + 2 D[u[x, y], {y, 2}] == 0, u, {x, y}]  (* a mixed derivative: here 3^2 - 4 1 2 = 1 *)
In[5]:= PDEClassify[D[u[x, y], x, y] == 0, u, {x, y}]  (* the wave equation in characteristic coordinates *)
In[6]:= PDEClassify[D[u[x, y], {x, 2}] + D[u[x, y], {y, 2}] + k^2 u[x, y] == 0, u, {x, y}]  (* the Helmholtz equation: lower order terms do not matter *)
In[7]:= PDEClassify[D[v[s, t], t] + s^2/2 D[v[s, t], {s, 2}] + s D[v[s, t], s] - v[s, t] == 0, v, {s, t}]  (* an equation of Black-Scholes type *)
In[8]:= PDEClassify[y D[u[x, y], {x, 2}] + D[u[x, y], {y, 2}] == 0, u, {x, y}]  (* unevaluated: the type depends on the sign of y *)
```

### Notes

`PDEClassify[eqn, u, {v1, v2}]` classifies a second-order equation by the discriminant
`B^2 - 4 A C` of its principal part `A u_{v1 v1} + B u_{v1 v2} + C u_{v2 v2}`:

| Discriminant | Result | Example |
|---|---|---|
| positive | `"Hyperbolic"` | the wave equation |
| zero | `"Parabolic"` | the heat equation |
| negative | `"Elliptic"` | Laplace's equation |

- Only the second-order terms count; the other terms may contain `u` in any way.
- When the sign of the discriminant is not known, as for Tricomi's equation `y u_xx + u_yy == 0` or for a symbolic wave speed, the call stays unevaluated. Assumptions are not used: put in a number for the parameter.
- It also stays unevaluated for first-order equations, for equations of order above two, when the second-order derivatives do not enter linearly, and for other than two variables.
