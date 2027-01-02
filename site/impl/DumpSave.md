---
source: src/sciio/mx_defs.c
references:
  - "Y. Collet, *xxHash: fast digest algorithm*, XXH64 specification (the block checksum)."
---
**Algorithm.** `builtin_dump_save` turns each requested symbol into a *record*, an ordinary expression `{symbol, attributes, options, docstring, numeric flag, own, down, sub, up, format, N values, messages, defaults}`, and hands the list of records to the MX encoder that `Export` uses. Rules are taken as the symbol table holds them, `{pattern, replacement, flags}`, where the flags record whether `:=` made the rule and how many of its conditions stood on the right-hand side; `Definition` therefore prints the same text after a round trip. Messages and default values are stored by the system as rules of `MessageName` and `Default`, and the ones that belong to the symbol are picked out of those lists. A context is one pass over the symbol table. Rules that Mathilda's own library files installed are never saved.

`Get` recognises the file by its first eight bytes. The whole file is decoded and the shape of every record checked before the first definition changes. When a symbol has no rules of a kind yet, the saved ones are appended in their saved order (`symtab_restore_list_begin`) instead of being placed one by one. That keeps two patterns that cover each other from changing places, and makes loading linear in the number of rules: 4000 pattern rules take 3 ms, where placing each took 2.6 s.

**Data structures.** Records are plain expressions that share the symbol table's own pattern and replacement nodes by reference count, so nothing is copied to save it. The file is described in `docs/design/mx_format.md`: a 64-byte header, a table of symbol names, a postfix stream of nodes, and large numeric buffers in sections of their own, in checksummed blocks of at most 4 MiB.

**Complexity / limits.** Saving and loading are linear in the size of the definitions. Loading onto a symbol that already has different rules places each rule by generality as usual. Streams and loaded foreign functions mean nothing in another process. A loaded name such as `x$12` moves `$ModuleNumber` past 12, so a later `Module` cannot make the same symbol. `HoldRest`, `Protected`.
