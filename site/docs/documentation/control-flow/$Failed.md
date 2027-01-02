# $Failed

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$Failed`**

is the result of an operation that could not be carried out, such as reading a file that does not exist. A message usually says why.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Reading a file that does not exist

```mathematica
In[1]:= Quiet[Get["/tmp/mathilda_no_such_file.m"]]
Out[1]= $Failed
```

Testing for failure

```mathematica
In[2]:= Quiet[OpenRead["/tmp/mathilda_no_such_file"]] === $Failed
Out[2]= True
```

Text with a syntax error

```mathematica
In[3]:= Quiet[ToExpression["1 +"]]
Out[3]= $Failed
```

Your own code can use it in the same way

```mathematica
In[4]:= Quiet[Check[1/0, $Failed]]
Out[4]= $Failed
```

```mathematica
In[5]:= inverse[0] = $Failed; inverse[x_] := 1/x; inverse /@ {2, 0, 5}
Out[5]= {1/2, $Failed, 1/5}
```

Keeping the results that worked

```mathematica
In[6]:= DeleteCases[inverse /@ {2, 0, 5}, $Failed]
Out[6]= {1/2, 1/5}
```

It is an ordinary symbol and does not stop a computation

```mathematica
In[7]:= $Failed + 1
Out[7]= 1 + $Failed
```

```mathematica
In[8]:= Attributes[$Failed]
Out[8]= {Protected}
```

## Implementation notes

**What it is.** `$Failed` is an inert symbol, interned as `SYM_DollarFailed`, with no value and no handler. The evaluator attaches no meaning to it: it does not propagate, and an expression that contains it is evaluated as usual.

**Who produces it.** Builtins whose work depends on something outside the expression return it after they have issued a message through `mth_message`: reading and opening files (`Get`, `Import`, `OpenRead`, `ReadList`), `ToExpression` on text that does not parse, and the process and URL functions, among others. About forty source files use it.

**Who reads it.** Mostly user code, with `=== $Failed`. Some C callers compare a result with the interned pointer to detect the failure of a step. The attribute table in `attr.c` gives it `Protected`, so it cannot be assigned.

**Attributes:** `Protected`.

## References

- Source: [`src/attr.c`](https://github.com/stblake/mathilda/blob/main/src/attr.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)

## Notes & additional examples

### Notes

- `$Failed` is a symbol without a value. A function returns it when it could not do its work; a message usually says why.
- This differs from a call that stays unevaluated, which means that no rule applied to the arguments.
- Test for it with `===`. The comparison `== $Failed` stays unevaluated for symbolic results.
- Attributes: `Protected`.
