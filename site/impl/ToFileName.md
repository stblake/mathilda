---
source:
  - src/files.c
---
**Algorithm.** `builtin_tofilename` accepts a string or a list of strings for the directories and an optional string name. It appends each directory with `tfn_append`, which drops the piece's trailing separators (and its leading ones after a separator already written), writes one `/` after it, skips empty pieces, and treats a piece made only of separators as the root. The name is appended last without a trailing separator.

**Data structures.** One growable `char` buffer (starting at 64 bytes, doubled as needed).

**Complexity / limits.** O(total length). Purely textual. A non-string argument leaves the call unevaluated without a message.
