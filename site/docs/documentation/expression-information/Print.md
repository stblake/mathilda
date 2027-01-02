# Print

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Print[expr1, expr2, ...]`**

prints each argument to stdout, concatenated without separator and followed by a newline, and returns Null.  Arguments are formatted in the default output form (matching the REPL's Out display).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Print["Result: ", x + y] Result: x + y
Out[1]= Null (Result:x + y)

In[2]:= Print[x + y // FullForm] Plus[x, y]
Out[2]= Null (x + y)
```

### Applications (9)

Prints Hello, without quotes

```mathematica
In[3]:= Print["Hello"]
```

Prints x = 1024; the arguments are joined without spaces

```mathematica
In[4]:= Print["x = ", 2^10]
```

Prints 1/3 and 0.333333

```mathematica
In[5]:= Print[1/3, " and ", N[1/3]]
```

Prints three lines

```mathematica
In[6]:= Do[Print[i, " squared is ", i^2], {i, 3}]
```

Prints Times[a, Power[b, -1]]

```mathematica
In[7]:= Print[FullForm[a/b]]
```

Prints two lines

```mathematica
In[8]:= Print["first line\nsecond line"]
```

Prints an empty line

```mathematica
In[9]:= Print[]
```

Prints computing; the value of the input is 5

```mathematica
In[10]:= (Print["computing"]; 2 + 3)
Out[10]= 5
```

The value of Print itself is Null

```mathematica
In[11]:= Print[5] === Null
Out[11]= True
```

## Implementation notes

**Algorithm.** `builtin_print` writes each evaluated argument with `print_standard`, adds a newline, flushes the output and returns
`Null`. While it runs, `g_print_output_form` is set, which makes the printer write strings without quotes. It also switches `Format`
definitions off (`g_apply_formats`), so the expression itself is shown.

**Output.** The text goes to standard output. Flushing after every call means that lines appear at once even when the output is a
pipe, and are not lost if the process is stopped. An interactive session routes the text past its status line.

**Related functions.** `Echo` and `EchoTiming` call the same code through `echo_print_line`.

**Complexity / limits.** Proportional to the size of the text. Any number of arguments is accepted, including none. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Null](../../control-flow/Null/), [FullForm](../../expression-information/FullForm/), [InputForm](../../expression-information/InputForm/)

- Source: [`src/print.c`](https://github.com/stblake/mathilda/blob/main/src/print.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_file_io.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_file_io.c)
- Tests: [`tests/test_bertrand_verbose.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bertrand_verbose.c)

## Notes & additional examples

### Notes

`Print[e1, e2, ...]` writes its arguments to standard output, one after the other, and ends the line. Strings are written without quotes. The
result is `Null`, so nothing else is displayed. Text that is printed is not part of the value of an
expression and cannot be used in a later calculation; return a value for that.

Use `Echo` to print a value and pass it on, `Message` for warnings that `Quiet` can suppress, and
`WriteString` to write to a file.
