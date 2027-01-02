# MixedGraphQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MixedGraphQ[g]`**

gives True if g has both directed and undirected edges.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= {MixedGraphQ[Graph[{1->2, 2<->3}]], MixedGraphQ[Graph[{1->2}]], MixedGraphQ[CycleGraph[3]], MixedGraphQ[x]}
Out[1]= {True, False, False, False}
```

### Applications (9)

One directed and one undirected edge

```mathematica
In[2]:= MixedGraphQ[Graph[{1, 2, 3}, {1 -> 2, 2 <-> 3}]]
Out[2]= True
```

All edges undirected

```mathematica
In[3]:= MixedGraphQ[CycleGraph[3]]
Out[3]= False
```

All edges directed

```mathematica
In[4]:= MixedGraphQ[Graph[{1, 2}, {1 -> 2}]]
Out[4]= False
```

No edges at all

```mathematica
In[5]:= MixedGraphQ[Graph[{1, 2}, {}]]
Out[5]= False
```

False, not unevaluated, for anything that is not a graph

```mathematica
In[6]:= MixedGraphQ["text"]
Out[6]= False
```

Application: a street map with one-way and two-way streets

```mathematica
In[7]:= streets = Graph[{a, b, c, d}, {DirectedEdge[a, b], DirectedEdge[b, c], UndirectedEdge[c, d], UndirectedEdge[d, a]}]; MixedGraphQ[streets]
Out[7]= True
```

The same answer from the edge list: both kinds occur

```mathematica
In[8]:= Counts[Head /@ EdgeList[streets]]
Out[8]= <|DirectedEdge -> 2, UndirectedEdge -> 2|>
```

A mixed graph is neither directed nor undirected

```mathematica
In[9]:= {DirectedGraphQ[streets], UndirectedGraphQ[streets]}
Out[9]= {False, False}
```

Two-way streets can be used in both directions, so every place can be reached from every other

```mathematica
In[10]:= StronglyConnectedComponents[streets]
Out[10]= {{a, b, c, d}}
```

## Implementation notes

**Algorithm.** `builtin_mixed_graph_q` asks `graph_directed_edge_count` for the number of directed edges and compares it with the length of the edge list. The graph is mixed when the count is above zero and below the total.

**Data structures.** None of its own. The number of directed edges is kept in the record that the graph module stores for each graph it has validated, so a second question about the same graph does not count again.

**Complexity / limits.** Linear in the number of edges for a graph that has not been validated yet, constant after that. An argument that is not a valid graph gives `False`, as with the other predicates; a call with a number of arguments other than one stays unevaluated. `Protected`.

- `Protected`. A non-graph argument gives `False`.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [Protected](../../expression-information/Protected/), [False](../../control-flow/False/)

- Source: [`src/graph/gops_preds.c`](https://github.com/stblake/mathilda/blob/main/src/graph/gops_preds.c)
- Specification: [`docs/spec/builtins/graphs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphs.md)
- Tests: [`tests/test_graph_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graph_ops.c)

## Notes & additional examples

### Notes

`MixedGraphQ[g]` is `True` when `g` has at least one directed and at least one undirected edge. It is `False` for a graph without edges and for anything that is not a graph.

Some functions are defined only for graphs of one kind and stay unevaluated on a mixed graph, among them `LineGraph` and `FindSpanningTree`. Use `MixedGraphQ` to test for that.

See also: `DirectedGraphQ`, `UndirectedGraphQ`, `GraphQ`.
