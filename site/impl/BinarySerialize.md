---
source: src/sciio/mx_write.c
references:
  - "Y. Collet, *xxHash: fast digest algorithm*, XXH64 specification (the block checksum)."
---
**Algorithm.** One pass over the expression (`mx_encode`) writes a *postfix* stream: the parts of a node come before the node, so the reader needs only a stack. The walk keeps its own stack too, and an expression a million levels deep does not use up the C stack. Integers are zigzag variable-length numbers, machine reals their eight bytes, big integers and arbitrary-precision reals their exact binary words (`mpz_export`; an odd mantissa and an exponent). Each symbol name is written once, in a table, and used by index.

A node that something else also refers to (reference count above one) is numbered when it is written, and later occurrences are a reference to the number. That is found through a hash table on the node's address, which ordinary unshared nodes never touch. `LinkedList` and the other containers with an identity are numbered by their payload, so two names for one list are still one list after reading.

Numeric buffers of 4 KiB and more do not pass through the stream. They are noted during the walk and then written directly from the array that owns them.

**Data structures.** Two growing byte buffers (symbols and nodes), a list of borrowed buffers, and open-addressing pointer tables for symbols and shared nodes. Everything is cut into blocks of at most 4 MiB, each with an XXH64 checksum and compressed on its own if asked. All of it is little-endian, whatever the machine. The layout is specified in `docs/design/mx_format.md`.

**Complexity / limits.** Linear in the number of *distinct* nodes plus the bytes of the arrays. Interrupts and `TimeConstrained` are polled every 65,536 nodes and at every block. A `CompiledFunction` is stored as its source and compiled again on reading. `Protected`; packed-aware, so arrays are never unpacked.
