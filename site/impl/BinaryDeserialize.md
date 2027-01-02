---
source: src/sciio/mx_read.c
references:
  - "Y. Collet, *xxHash: fast digest algorithm*, XXH64 specification (the block checksum)."
---
**Algorithm.** `mx_decode` checks the header, loads the symbol table and the node stream, and runs the stream as a small stack program: each opcode builds one node, taking its parts from the stack. There is no recursion, so depth is limited by memory only. Every symbol name is looked up once per file. A large array is read straight into the buffer that will own it.

The input is treated as hostile. The checksums find accidents, but anyone can compute one, so every length is compared with the bytes that remain before memory is allocated, every index with its table, and every payload that other code indexes by is validated: array shapes, truth values, finiteness in a packed list, and the row pointers and column order of a `SparseArray`. An opcode or code the reader does not know is an error, never skipped. The test suite reads about 120,000 damaged inputs with their checksums recomputed.

**Data structures.** A value stack, the table of symbol nodes, and the table of shared nodes, one reference to each. Hashes, evaluation stamps and an Association's index are not stored and are rebuilt when first needed.

**Complexity / limits.** Linear in the input. Most of the time for a symbolic result goes into evaluating it afterwards: 50,000 terms decode in about 0.09 s and evaluate in a further 0.13 s. A file compressed by a library this build does not include gives `mxcodec`. `Protected`.
