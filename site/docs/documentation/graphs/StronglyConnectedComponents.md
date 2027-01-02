# StronglyConnectedComponents

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StronglyConnectedComponents[g]`**

gives the strongly connected components of g (following edge directions), in the same order as ConnectedComponents on a directed graph.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= StronglyConnectedComponents[Graph[{1,2,3},{1->2,2->3}]]
Out[1]= {{3}, {2}, {1}}

In[2]:= StronglyConnectedComponents[Graph[{1,2,3,4},{1->2,2->1,2->3,3->4,4->3}]]
Out[2]= {{3, 4}, {1, 2}}

In[3]:= StronglyConnectedComponents[PathGraph[3]]
Out[3]= {{1, 2, 3}}
```

### Applications (9)

The cycle 1, 2, 3 and the vertex 4, which has no way back

```mathematica
In[4]:= StronglyConnectedComponents[Graph[{1 -> 2, 2 -> 3, 3 -> 1, 3 -> 4}]]
Out[4]= {{4}, {1, 2, 3}}
```

Without cycles every vertex is its own component

```mathematica
In[5]:= StronglyConnectedComponents[Graph[{1 -> 2, 2 -> 3, 3 -> 4}]]
Out[5]= {{4}, {3}, {2}, {1}}
```

An undirected edge can be followed both ways

```mathematica
In[6]:= StronglyConnectedComponents[Graph[{1, 2, 3}, {1 <-> 2}]]
Out[6]= {{1, 2}, {3}}
```

With directions ignored the same path is one component

```mathematica
In[7]:= WeaklyConnectedComponents[Graph[{1 -> 2, 2 -> 3, 3 -> 4}]]
Out[7]= {{1, 2, 3, 4}}
```

Isolated vertices

```mathematica
In[8]:= StronglyConnectedComponents[Graph[{1, 2}, {}]]
Out[8]= {{1}, {2}}
```

Every vertex reaches every other exactly when there is one component

```mathematica
In[9]:= Length[StronglyConnectedComponents[Graph[{1 -> 2, 2 -> 3, 3 -> 1}]]] == 1
Out[9]= True
```

Application: functions that call each other recursively

```mathematica
In[10]:= calls = Graph[{"main" -> "parse", "parse" -> "expr", "expr" -> "term", "term" -> "expr", "main" -> "print"}]; Select[StronglyConnectedComponents[calls], Length[#] > 1 &]
Out[10]= {{"expr", "term"}}
```

Turning all edges around does not change the components

```mathematica
In[11]:= Sort[Sort /@ StronglyConnectedComponents[calls]] == Sort[Sort /@ StronglyConnectedComponents[Graph[Reverse /@ EdgeRules[calls]]]]
Out[11]= True
```

A list of edges can stand for the graph

```mathematica
In[12]:= StronglyConnectedComponents[{1 -> 2, 2 -> 1, 2 -> 3}]
Out[12]= {{3}, {1, 2}}
```

## Algorithm

components.c - connected-component builtins.

```text
  ConnectedComponents[g]          Mathematica's semantics, which depend on g:
                                    - g has a directed edge: the STRONGLY
                                      connected components, in an order with no
                                      edge from c_i to any later c_j (sinks
                                      first) -- Tarjan's completion order;
                                    - g is undirected: the components, largest
                                      first (ties by first appearance).
  ConnectedComponents[g, {v...}]  only the components containing some v.
  WeaklyConnectedComponents[g]    components of the underlying undirected
                                  graph, largest first; [g, {v...}] as above.
  StronglyConnectedComponents[g]  strong components (Tarjan) in the same
                                  sinks-first order as the directed
                                  ConnectedComponents (a Mathilda extension;
                                  Mathematica spells it ConnectedComponents).
```

Every form lists the vertices of a component in VertexList order.

Ordering, checked against Mathematica 15: Tarjan run from the vertices in VertexList order, following out-edges in EdgeList order, emits the strong components exactly in the order Mathematica returns them -- e.g. ConnectedComponents[{3->1, 1->5, 2->4, 2->6, 3->5, 4->6}] is {{5}, {1}, {3}, {6}, {4}, {2}} in both. Mathematica's order WITHIN an undirected component, and between equal-sized undirected components, follows no documented rule (it is not stable across such ties), so those use VertexList order and first appearance respectively.

Memory (SPEC section 4): results are freshly allocated; res is never touched, so the evaluator frees it on success and keeps it on NULL.

## Implementation notes

**Algorithm.** `builtin_strongly_connected_components` calls `components_driver` in the mode `CC_STRONG`. This labels the vertices with Tarjan's algorithm (`graph_strong_label`): one depth-first search that gives each vertex a number and the lowest number it can reach, and closes a component when the two agree at its first vertex. An undirected edge is entered in both directions.

A component is complete only after all components that can be reached from it, so this order puts sinks before sources. `ConnectedComponents` uses the same code on a directed graph.

**Data structures.** A compressed adjacency array (`GraphAdj`), arrays for the two numbers per vertex, a byte mask for the vertices on the stack, and an explicit stack in place of C recursion, so a long path cannot overflow the C stack.

**Complexity / limits.** Linear in vertices plus edges. `graph_coerce` turns a list of edges into a graph. An argument that is neither leaves the call unevaluated. Exactly one argument is accepted; the selection of components by a list of vertices exists only in `ConnectedComponents` and `WeaklyConnectedComponents`. `Protected`.

- `Protected`. Tarjan's algorithm, listed in the same sinks-first order as
  `ConnectedComponents` on a directed graph (the reference has no separate head:
  there `ConnectedComponents` is the strong notion). On an undirected graph the
  strong components are the ordinary ones.
- Unevaluated on a non-graph.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [ConnectedComponents](../../graphs/ConnectedComponents/)

- R. E. Tarjan, *Depth-first search and linear graph algorithms*, SIAM J. Comput. **1** (1972) 146-160.
- Source: [`src/graph/components.c`](https://github.com/stblake/mathilda/blob/main/src/graph/components.c)
- Specification: [`docs/spec/builtins/graphs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphs.md)
- Tests: [`tests/test_graph.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graph.c)

## Notes & additional examples

### Notes

Two vertices are in the same strongly connected component when each can be reached from the other along the directions of the edges. An undirected edge can be followed both ways, so for an undirected graph these are the ordinary connected components.

The argument is a graph or a list of edges. The components come out in the order in which the algorithm completes them: a component appears before those that lead to it.

See also: `ConnectedComponents`, `WeaklyConnectedComponents`, `ConnectedGraphQ`.
