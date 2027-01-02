### Worked examples

```mathematica
In[1]:= ListPlot[{1, 3, 2, 5, 4}, Joined -> True]  (* a line through the data *)
In[1]:= ListPlot[{1, 3, 2, 5, 4}, Joined -> False]  (* separate points, the default *)
In[1]:= ListPlot[{1, 3, 2}, Joined -> True][[1]]  (* the points become one Line *)
In[1]:= ListPlot[{Accumulate[{1, 2, -1, 3, -2, 4}], {1, 1, 2, 2, 3, 3}}, Joined -> True, PlotStyle -> {Blue, Red}]  (* every data set is joined *)
In[1]:= DiscretePlot[Fibonacci[n], {n, 1, 8}, Joined -> True]  (* in DiscretePlot the filling follows the line *)
```

### Notes

`Joined` is an option of `ListPlot` and `DiscretePlot`. `True` connects the points of each data set with
straight lines. `False` or `Automatic` shows the points themselves. The value applies to all data sets
together; a list with one value for each set is not read.
