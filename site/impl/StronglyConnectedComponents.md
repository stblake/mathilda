---
source: src/graph/components.c
references:
  - "R. E. Tarjan, *Depth-first search and linear graph algorithms*, SIAM J. Comput. **1** (1972) 146-160."
---
**Algorithm.** `builtin_strongly_connected_components` calls `components_driver` in the mode `CC_STRONG`. This labels the vertices with Tarjan's algorithm (`graph_strong_label`): one depth-first search that gives each vertex a number and the lowest number it can reach, and closes a component when the two agree at its first vertex. An undirected edge is entered in both directions.

A component is complete only after all components that can be reached from it, so this order puts sinks before sources. `ConnectedComponents` uses the same code on a directed graph.

**Data structures.** A compressed adjacency array (`GraphAdj`), arrays for the two numbers per vertex, a byte mask for the vertices on the stack, and an explicit stack in place of C recursion, so a long path cannot overflow the C stack.

**Complexity / limits.** Linear in vertices plus edges. `graph_coerce` turns a list of edges into a graph. An argument that is neither leaves the call unevaluated. Exactly one argument is accepted; the selection of components by a list of vertices exists only in `ConnectedComponents` and `WeaklyConnectedComponents`. `Protected`.
