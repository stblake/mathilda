### Worked examples

```mathematica
In[1]:= Export["/tmp/mathilda_tokenwords.txt", "x1=a+b*c"]; ReadList["/tmp/mathilda_tokenwords.txt", Word]  (* without the option there is one word *)
In[2]:= ReadList["/tmp/mathilda_tokenwords.txt", Word, TokenWords -> {"+", "*", "="}]  (* each token is a word of its own *)
In[3]:= ReadList["/tmp/mathilda_tokenwords.txt", Word, WordSeparators -> {"+", "*", "="}]  (* separators are dropped instead *)
In[4]:= Export["/tmp/mathilda_tokenwords.txt", "if a>=b then c>d"]; ReadList["/tmp/mathilda_tokenwords.txt", Word, TokenWords -> {">", ">="}]  (* the longest token that fits is taken *)
In[5]:= Read["/tmp/mathilda_tokenwords.txt", {Word, Word, Word}, TokenWords -> {">="}]  (* Read takes the option too *)
In[6]:= Close["/tmp/mathilda_tokenwords.txt"]; Cases[Options[ReadList], _[TokenWords, _]]  (* the default is no tokens *)
```

### Notes

`TokenWords` is an option of `Read` and `ReadList` that matters for the type `Word`. It gives a list
of strings that are read as words by themselves even when no separator stands next to them. The
default is `{}`.

Use it to split formulas or program text, where the operators are written close to their
operands. Spaces and line ends still separate words and are not returned. The related options are
`WordSeparators`, `RecordSeparators`, `NullWords` and `NullRecords`.
