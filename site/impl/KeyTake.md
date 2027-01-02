---
source: src/assoc.c
---
**Algorithm.** `builtin_keytake` and `KeyDrop` share the routine `assoc_key_select`, with a flag that says which is meant. The second argument is read as one key, or as a list of keys.

To take keys, two hash indexes are built: one over the requested keys, which also records where each occurs last, and one over the keys of the association. The requested keys are then visited in order, and the entry of each one that exists is copied to the result. This is why the result follows the order of the request. A repeated key is used only at its last occurrence. The entry is copied as a whole, so a delayed rule stays delayed.

If the first argument is a list of associations, the same is done for each of them.

**Data structures.** Two open-addressing hash tables (`KeyIndex`) that live during the call, and an array of entries for the new association. Values are shared with the original by reference count.

**Complexity / limits.** Linear: one probe for each entry and each requested key. Building the index over the association costs time in proportion to its length even if only one key is wanted; to read one value use `Lookup` or `assoc[key]`. A first argument that is not an association or a list of them leaves the call unevaluated. Attribute: `Protected`.
