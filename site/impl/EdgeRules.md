---
source: src/graph/gops_edit.c
---
**Algorithm.** `builtin_edge_rules` checks that its argument is a valid graph (`graph_is_valid`), then goes through the stored edge list. For each edge it takes the two endpoints and puts them in a `Rule`, without looking at whether the head is `DirectedEdge` or `UndirectedEdge`. The order is the stored order, the same as in `EdgeList`.

**Data structures.** None apart from the resulting `List`. Vertices are shared with the graph by reference count, so large vertex expressions are not copied. No adjacency structure is built.

**Complexity / limits.** Linear in the number of edges. Takes exactly one argument; an argument that is not a valid graph leaves the call unevaluated. Edge weights and options of the graph do not appear in the result. `Protected`.
