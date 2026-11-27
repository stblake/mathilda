### Worked examples

```mathematica
In[1]:= Format[pt[x_, y_]] := StringForm["<``, ``>", x, y]; pt[1, 2]  (* the display rule applies to the printed result *)
```

```mathematica
In[1]:= {pt[1, 2], pt[a, b]}  (* it applies inside lists too *)
```

```mathematica
In[1]:= FullForm[pt[1, 2]]  (* the underlying expression is unchanged *)
```

```mathematica
In[1]:= InputForm[pt[1, 2]]  (* plain Format rules never apply in InputForm *)
```

```mathematica
In[1]:= Format[ang[t_]] := Row[{t, "°"}]; ang[30]  (* a Row as the display form *)
```

```mathematica
In[1]:= Format[sgn[x_]] := "pos" /; x > 0; {sgn[2], sgn[-2]}  (* a delayed rule with a condition applies only where the test is True *)
```

```mathematica
In[1]:= Format[z1[x_]] := z2[x]; Format[z2[x_]] := "nine"; z1[1]  (* a formatted result is formatted again *)
```

```mathematica
In[1]:= Format[cc[x_], TeXForm] := x^2; TeXForm[cc[a]]  (* a rule for one form applies only in that form *)
```

### Notes

- `Format[expr] := rhs` and `Format[expr, form] := rhs` store display rules in the `FormatValues` of the symbol `expr` is keyed on; they never change evaluation, and `FullForm` and `InputForm` show the raw expression.
- The REPL output and `ToString` apply plain rules; `Format[lhs, InputForm]` and `Format[lhs, TeXForm]` rules apply only in that form. A rule that keeps producing a match stops with `Format::forml`.
- Formatting a `Protected` symbol gives `SetDelayed::write`. `Clear[s]` removes the rules.
- Attributes: `Protected`.
