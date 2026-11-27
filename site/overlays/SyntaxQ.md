### Worked examples

```mathematica
In[1]:= SyntaxQ["1 + 2"]  (* a complete expression *)
```

```mathematica
In[1]:= SyntaxQ /@ {"a+b", "a+", "{1,2}", "{1,2"}  (* incomplete input is False *)
```

```mathematica
In[1]:= SyntaxQ["a +* b"]  (* a malformed operator sequence *)
```

```mathematica
In[1]:= SyntaxQ["x = 1; y = 2"]  (* several statements are fine; nothing is evaluated *)
```

```mathematica
In[1]:= {SyntaxQ[""], SyntaxQ["   "], SyntaxQ["f[x"]}  (* empty is False, whitespace alone True, an unclosed bracket False *)
```

```mathematica
In[1]:= SyntaxQ[3]  (* a non-string emits SyntaxQ::string and stays unevaluated *)
```

### Notes

- `SyntaxQ[s]` is `True` when `s` parses as a sequence of complete statements, read as `ToExpression` reads it. Nothing is evaluated, so it is safe on untrusted text.
- The empty string is `False`. Whitespace alone, or a comment alone, is `True`. An unterminated `(*` comment is `False`, while `(*` inside a string literal is just text.
- Attributes: `Protected`.
