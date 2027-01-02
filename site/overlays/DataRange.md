### Worked examples

```mathematica
In[1]:= ListPlot[{1, 4, 9}][[1]]  (* without the option the x values are 1, 2, 3 *)
In[1]:= ListPlot[{1, 4, 9}, DataRange -> {0, 1}][[1]]  (* the same heights spread over 0 to 1 *)
In[1]:= ListPlot[Table[Sin[t], {t, 0, 6.2, 0.1}], DataRange -> {0, 6.2}, Joined -> True]  (* samples shown against the true variable *)
In[1]:= ListPlot[{{1, 2}, {3, 4}}, DataRange -> All][[1]]  (* All reads pairs as two data sets, not as points *)
In[1]:= ListPlot[{{5, 1}, {6, 4}}, DataRange -> {0, 1}][[1]]  (* pairs already contain their x values, so the range is not used *)
```

### Notes

`DataRange` is an option of `ListPlot`. It gives the x values of data that are only heights:

- `Automatic` (default): 1, 2, 3, ...
- `{xmin, xmax}`: equally spaced from `xmin` to `xmax`.
- `All`: as `Automatic`, and a list of pairs is read as several data sets instead of points.

Another value gives the message `ListPlot::drng`.
