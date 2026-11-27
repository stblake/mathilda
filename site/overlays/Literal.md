### Worked examples

```mathematica
In[1]:= Cases[{a + b, x^2, a + c}, Literal[_ + _]]  (* the pattern is held, so it is not simplified to 2 _ *)
```

```mathematica
In[1]:= Hold[1 + 1, 2] /. Literal[1 + 1] -> two  (* a held subject matched literally *)
```

```mathematica
In[1]:= g[Literal[a + b]] := 42; g[a + b]  (* it works on the left-hand side of an assignment *)
```

```mathematica
In[1]:= MatchQ[Unevaluated[1 + 1], Literal[1 + 1]]  (* the same answer HoldPattern gives *)
```

```mathematica
In[1]:= ReleaseHold[Literal[1 + 1]]  (* unlike HoldPattern, ReleaseHold does not remove it *)
```

```mathematica
In[1]:= HoldPattern[x_ + y_] === Literal[x_ + y_]  (* it is a distinct symbol *)
```

### Notes

- An obsolete synonym of `HoldPattern`, kept for old packages: the matcher's `SYM_IS_HOLDPATTERN` test accepts both heads, so every pattern consumer treats them identically.
- It is still a distinct symbol: it prints as `Literal`, is not `SameQ` to the equivalent `HoldPattern`, and `ReleaseHold` does not strip it.
- Attributes: `HoldAll`, `Protected`. New code should use `HoldPattern`.
