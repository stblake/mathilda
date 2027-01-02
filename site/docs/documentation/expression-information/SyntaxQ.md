# SyntaxQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SyntaxQ["string"]`**

gives True if the string reads as a sequence of complete, syntactically valid statements, and False otherwise.  Nothing is evaluated.  SyntaxQ\[""\] is False.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A complete expression

```mathematica
In[1]:= SyntaxQ["1 + 2"]
Out[1]= True
```

Incomplete input is False

```mathematica
In[2]:= SyntaxQ /@ {"a+b", "a+", "{1,2}", "{1,2"}
Out[2]= {True, False, True, False}
```

A malformed operator sequence

```mathematica
In[3]:= SyntaxQ["a +* b"]
Out[3]= False
```

Several statements are fine; nothing is evaluated

```mathematica
In[4]:= SyntaxQ["x = 1; y = 2"]
Out[4]= True
```

Empty is False, whitespace alone True, an unclosed bracket False

```mathematica
In[5]:= {SyntaxQ[""], SyntaxQ["   "], SyntaxQ["f[x"]}
Out[5]= {False, True, False}
```

A non-string emits SyntaxQ::string and stays unevaluated

```mathematica
In[6]:= SyntaxQ[3]
Out[6]= SyntaxQ[3]
```

## Implementation notes

**Algorithm.** `builtin_syntaxq` (`src/core.c`) requires one string argument (otherwise `SyntaxQ::string` or the argument-count message). The empty string is `False`. A pre-scan skips string literals and tracks nested `(* ... *)` depth, so an unterminated comment is `False` rather than parsing as nothing. The string is then parsed with `parse_statement_sequence`, the statement reader `ToExpression` also uses, with `parse_set_quiet` on so a syntax error is not reported. Any parse failure gives `False`. No statement is evaluated.

**Data structures.** Parsed `Expr` trees, discarded immediately.

**Complexity / limits.** Linear in the length of the string. Only syntax is checked: a well-formed string is `True` whatever it would do when evaluated.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [ToExpression](../../expression-information/ToExpression/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_files.c`](https://github.com/stblake/mathilda/blob/main/tests/test_files.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

- `SyntaxQ[s]` is `True` when `s` parses as a sequence of complete statements, read as `ToExpression` reads it. Nothing is evaluated, so it is safe on untrusted text.
- The empty string is `False`. Whitespace alone, or a comment alone, is `True`. An unterminated `(*` comment is `False`, while `(*` inside a string literal is just text.
- Attributes: `Protected`.
