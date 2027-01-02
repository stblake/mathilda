---
source: src/graph/gops_preds.c
---
**Algorithm.** `builtin_mixed_graph_q` asks `graph_directed_edge_count` for the number of directed edges and compares it with the length of the edge list. The graph is mixed when the count is above zero and below the total.

**Data structures.** None of its own. The number of directed edges is kept in the record that the graph module stores for each graph it has validated, so a second question about the same graph does not count again.

**Complexity / limits.** Linear in the number of edges for a graph that has not been validated yet, constant after that. An argument that is not a valid graph gives `False`, as with the other predicates; a call with a number of arguments other than one stays unevaluated. `Protected`.
