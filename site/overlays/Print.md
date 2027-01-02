### Worked examples

```mathematica
In[1]:= Print["Hello"]  (* Prints Hello, without quotes *)
In[2]:= Print["x = ", 2^10]  (* Prints x = 1024; the arguments are joined without spaces *)
In[3]:= Print[1/3, " and ", N[1/3]]  (* Prints 1/3 and 0.333333 *)
In[4]:= Do[Print[i, " squared is ", i^2], {i, 3}]  (* Prints three lines *)
In[5]:= Print[FullForm[a/b]]  (* Prints Times[a, Power[b, -1]] *)
In[6]:= Print["first line\nsecond line"]  (* Prints two lines *)
In[7]:= Print[]  (* Prints an empty line *)
In[8]:= (Print["computing"]; 2 + 3)  (* Prints computing; the value of the input is 5 *)
In[9]:= Print[5] === Null  (* The value of Print itself is Null *)
```

### Notes

`Print[e1, e2, ...]` writes its arguments to standard output, one after the other, and ends the line. Strings are written without quotes. The
result is `Null`, so nothing else is displayed. Text that is printed is not part of the value of an
expression and cannot be used in a later calculation; return a value for that.

Use `Echo` to print a value and pass it on, `Message` for warnings that `Quiet` can suppress, and
`WriteString` to write to a file.
