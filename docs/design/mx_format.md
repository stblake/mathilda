# The MX binary expression format

`Export["f.mx", expr]`, `DumpSave`, `BinarySerialize` and their inverses store
expressions in a binary format of Mathilda's own. It is exact (every bit of
every number), fast (large arrays go to and from disk in one piece) and the
same on every platform. It is unrelated to other systems' files with the
extension `.mx`, which it neither reads nor writes.

Code: `src/sciio/mx_format.h` (constants, API), `mx_write.c`, `mx_read.c`,
`mx_common.c` (checksum, integer coding), `mx_defs.c` (definitions, `DumpSave`),
`mx_builtins.c` (`Import`, `Export`, `Get`, `BinarySerialize`,
`BinaryDeserialize`), `src/io/atomicfile.c` (replacing a file all at once).

## 1. File layout, version 1

All integers are little-endian. `varint` is unsigned LEB128 (at most 10 bytes);
`zigzag` maps a signed integer to an unsigned one as `(v << 1) ^ (v >> 63)`.

**Header, 64 bytes**

| offset | size | content |
|---|---|---|
| 0 | 8 | magic `"MTHX" 0D 0A 1A 0A` |
| 8 | 2 | major version (1) |
| 10 | 2 | minor version (0) |
| 12 | 1 | kind: 0 expression, 1 definitions |
| 13 | 1 | codec: 0 none, 1 zlib (gzip framing), 2 zstd |
| 14 | 2 | zero |
| 16 | 8 | number of symbols |
| 24 | 8 | bytes of the symbol section |
| 32 | 8 | bytes of the node section |
| 40 | 8 | bytes of all blobs |
| 48 | 8 | number of shared nodes |
| 56 | 8 | XXH64 (seed 0) of bytes 0-55 |

**Sections** follow: symbols, nodes, then each blob. A section is a run of
blocks of up to 4 MiB of payload, each

    u32 payload length | u32 stored length | u64 XXH64 of the stored bytes | stored bytes

Every block but the last of a section is full. Stored and payload lengths are
equal when the block is not compressed, which is also how a block that
compression would not shorten is written. The file is written and read strictly
in sequence; nothing seeks, so there is no 2 GB limit on any platform.

**Symbols**: `varint length | flags | name`, each distinct symbol once. The
name is the one the symbol table uses (the context included, except for
``Global` `` and ``System` ``), so reading does not depend on `$Context`. Flag 1:
made by an explicit ``System`name``.

**Nodes**: a postfix stream. A node's parts come before it; the reader pushes
each finished node on a stack and a compound pops its parts.

| op | node | after the opcode |
|---|---|---|
| 1 | Integer (64-bit) | zigzag varint |
| 2 | Real | 8 bytes |
| 3 | Symbol | varint symbol index |
| 4 | String | varint length, payload |
| 5 | big Integer | sign byte, varint number of 64-bit words, payload |
| 6 | arbitrary-precision Real | varint precision (bits), kind (0 zero, 1 regular, 2 infinite, 3 NaN; bit 7 negative); if regular: zigzag exponent, varint words, payload (an odd integer mantissa) |
| 7 | h[...] | varint n; pops h and n arguments |
| 8 | symbol[...] | varint symbol index, varint n; pops n arguments |
| 9 | array | dtype (0 float64, 1 float32, 2 complex64, 3 complex32, 4 int64, 5 bool), 1 if it is a packed List, varint rank, dimensions, payload |
| 10 | SparseArray | varint rank, dimensions, varint count, index width (4 or 8), value kind; payloads: row pointers, column indices, values. Pops the boxed values, then the background |
| 11 | LinkedList | value kind, varint length, payload; boxed: pops the values |
| 12 | PVector | the same |
| 13 | CompiledFunction | pops `{argument specs, body, attributes, flags, precision}` |
| 14 | reference | varint number of a shared node |

Value kinds: 0 empty, 1 int64, 2 float64, 3 complex, 4 boxed.

*Shared nodes.* Bit 7 of an opcode gives the finished node the next number
(0, 1, ...); a later opcode 14 stands for it. The writer numbers a node that
other holders refer to (reference count above one); a container with identity
(LinkedList, ...) is always numbered, by its payload, so two references to one
list are still one list after loading. `f[e, e]` nested 20 deep is 204 bytes
rather than the 6 MB of its text.

*Payloads* under 4096 bytes stand in the node stream. Longer ones are blobs:
the next blob of the file, in its own section. An uncompressed blob is written
from the array's own buffer and read straight into the new array's.

**Compatibility.** A reader refuses a larger major version and any opcode or
code it does not know; nothing is skipped. Files in `tests/data/mx/` fix the
bytes of version 1 and are never regenerated.

## 2. What is not stored

Hashes, evaluation stamps, an Association's index, compiled bytecode: all are
rebuilt. A CompiledFunction is compiled again from its source on loading. Open
streams and loaded foreign functions are saved as the expressions they print
as and mean nothing in another process.

## 3. Definitions

A definitions file holds one expression: the contexts that were named, then a
record per symbol (layout in `mx_defs.c`). Rules are stored as the symbol table
holds them, including whether `:=` made them and which conditions stood on the
right. The kernel's own library rules are never saved.

Loading **adds**, as reading the definitions from source would: a rule replaces
one with the same left-hand side, other rules stay, attributes are added,
options and messages are replaced. `Protected` does not prevent it, `Locked`
does. A context named in `DumpSave` goes on `$Packages` and `$ContextPath`.

When the symbol has no rules yet, they go in exactly the saved order
(`symtab_restore_list_begin`). Placing each again would swap two patterns that
cover each other, and is quadratic: 4000 pattern rules took 2.6 s, now 3 ms.

A loaded name such as `x$12` moves `$ModuleNumber` past 12, so that no later
`Module` makes the same symbol.

## 4. Untrusted input

The checksums find accidents; anyone can compute them. So every length is
checked against the bytes that remain before memory is allocated, every index
against its table, and every payload other code indexes by is validated: array
shapes, boolean bytes, finiteness in packed lists, sparse row pointers and
column order. Neither direction recurses on the C stack. A definitions file is
checked completely before the first definition changes.
`tests/test_mx_adversarial.c` tries every truncation and about 120,000
corruptions with the checksums recomputed.

Loading a file is still not safe in the sense of harmless: an expression is
evaluated when it is returned, and definitions are code. `{"MX",
"HeldExpression"}` returns the expression without evaluating it.

## 5. Interrupts and failures

Files are written beside the target and renamed over it when complete. Both
directions poll for Ctrl-C and `TimeConstrained` once per block and every 65,536
nodes, and release everything on the way out.

## 6. Measurements

Apple x86-64, best of several runs, seconds (2027-01-02):

| case | MX write | MX read | `Put` | `Get` | other |
|---|---|---|---|---|---|
| 10^6 packed reals | 0.007 | 0.003 | 1.96 | 0.66 | `numpy` save 0.006, load 0.002 |
| 10^7 packed reals | 0.051 | 0.046 | | | `numpy` save 0.069, load 0.028 |
| 50,000 symbolic terms | 0.019 | 0.22 (0.09 held) | 0.13 | 0.48 | `pickle` dump 0.15, load 0.10 |

Most of the 0.22 s is the evaluation of the result, which `Get` pays as well.
Reading an array costs more than `numpy` because every block is checksummed and
every element checked to be finite. The `pickle` tree is of tuples and strings.

## 7. Known limits

- A `ByteArray` is a List of Integers here, so `BinarySerialize` costs eight or
  more bytes of memory per byte. Files do not.
- Loading onto a symbol that already has *different* rules places each rule
  anew, so two patterns that cover each other may change places, as they may
  when source is read twice.
