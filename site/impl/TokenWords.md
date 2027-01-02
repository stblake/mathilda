---
source: src/io/read.c
---
**What it is.** An option name: an inert, `Protected` symbol. `src/io/read.c` and
`src/io/readlist.c` register the default `TokenWords -> {}` for `Read` and `ReadList`.

**Who reads it.** Both functions take the option from the call or the registered defaults and store
the strings in their reader settings (`ReadCfg`). `next_word` uses them. At each new word it
first asks `token_len` whether a token begins at the present position. If so, that token is
returned as the word. Otherwise it collects characters up to the next separator or the next token.

**Details.** When several tokens fit at the same place the longest is taken, so `">="` is not read as
`">"`. Tokens are compared byte by byte, and case matters. The separators are used up after a
word, whereas a token stays in place to be read next. The other read types ignore the option.
