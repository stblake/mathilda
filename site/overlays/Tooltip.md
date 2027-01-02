### Worked examples

```mathematica
In[1]:= t = Tooltip[x^2, "the square"]  (* prints as written; an interface shows x^2 with a pop-up label *)
In[1]:= {First[t], Last[t]}  (* the expression and its label are the two parts *)
In[1]:= Head[ToBoxes[t][[1]]]  (* for display it becomes a TooltipBox *)
In[1]:= Tooltip[1 + 1, "two"]  (* the arguments are evaluated *)
In[1]:= {Tooltip[1, "one"], Tooltip[2, "two"]} /. Tooltip[v_, _] :> v  (* remove the labels before computing *)
```

### Notes

`Tooltip[expr, label]` displays as `expr` and shows `label` when the mouse pointer rests on it. This needs an
interface that supports pop-up labels; the terminal prints the expression as written. With one argument,
the label is the expression itself.

It is only a wrapper for display. It is not removed by arithmetic, and the plot functions do not show it.
