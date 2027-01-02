# TokenWords

!!! note "Status: Experimental"
    present and registered, but lightly documented and not yet covered by dedicated tests.

## Description

**`TokenWords`**

is an option for Read and ReadList giving strings to be read as separate words even when not surrounded by word separators. The default is {}.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Without the option there is one word

```mathematica
In[1]:= Export["/tmp/mathilda_tokenwords.txt", "x1=a+b*c"]; ReadList["/tmp/mathilda_tokenwords.txt", Word]
Out[1]= {"x1=a+b*c"}
```

Each token is a word of its own

```mathematica
In[2]:= ReadList["/tmp/mathilda_tokenwords.txt", Word, TokenWords -> {"+", "*", "="}]
Out[2]= {"x1", "=", "a", "+", "b", "*", "c"}
```

Separators are dropped instead

```mathematica
In[3]:= ReadList["/tmp/mathilda_tokenwords.txt", Word, WordSeparators -> {"+", "*", "="}]
Out[3]= {"x1", "a", "b", "c"}
```

The longest token that fits is taken

```mathematica
In[4]:= Export["/tmp/mathilda_tokenwords.txt", "if a>=b then c>d"]; ReadList["/tmp/mathilda_tokenwords.txt", Word, TokenWords -> {">", ">="}]
Out[4]= {"if", "a", ">=", "b", "then", "c", ">", "d"}
```

Read takes the option too

```mathematica
In[5]:= Read["/tmp/mathilda_tokenwords.txt", {Word, Word, Word}, TokenWords -> {">="}]
Out[5]= {"if", "a", ">="}
```

The default is no tokens

```mathematica
In[6]:= Close["/tmp/mathilda_tokenwords.txt"]; Cases[Options[ReadList], _[TokenWords, _]]
Out[6]= {TokenWords -> {}}
```

## Implementation notes

**What it is.** An option name: an inert, `Protected` symbol. `src/io/read.c` and
`src/io/readlist.c` register the default `TokenWords -> {}` for `Read` and `ReadList`.

**Who reads it.** Both functions take the option from the call or the registered defaults and store
the strings in their reader settings (`ReadCfg`). `next_word` uses them. At each new word it
first asks `token_len` whether a token begins at the present position. If so, that token is
returned as the word. Otherwise it collects characters up to the next separator or the next token.

**Details.** When several tokens fit at the same place the longest is taken, so `">="` is not read as
`">"`. Tokens are compared byte by byte, and case matters. The separators are used up after a
word, whereas a token stays in place to be read next. The other read types ignore the option.

**Attributes:** `Protected`.

## References

- Source: [`src/io/read.c`](https://github.com/stblake/mathilda/blob/main/src/io/read.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`TokenWords` is an option of `Read` and `ReadList` that matters for the type `Word`. It gives a list
of strings that are read as words by themselves even when no separator stands next to them. The
default is `{}`.

Use it to split formulas or program text, where the operators are written close to their
operands. Spaces and line ends still separate words and are not returned. The related options are
`WordSeparators`, `RecordSeparators`, `NullWords` and `NullRecords`.
