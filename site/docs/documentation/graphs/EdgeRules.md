# EdgeRules

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`EdgeRules[g]`**

gives the edges of g as a list of rules u -\> v (undirected edges too), in EdgeList order.

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= EdgeRules[CycleGraph[3]]
Out[1]= {1 -> 2, 2 -> 3, 3 -> 1}

In[2]:= EdgeRules[Graph[{1->2, 2->3}]]
Out[2]= {1 -> 2, 2 -> 3}

In[3]:= EdgeRules[5]
Out[3]= EdgeRules[5]
```

### Applications (10)

The edges as rules

```mathematica
In[4]:= EdgeRules[Graph[{1 -> 2, 2 -> 3, 3 -> 1, 3 -> 4}]]
Out[4]= {1 -> 2, 2 -> 3, 3 -> 1, 3 -> 4}
```

Undirected edges become rules too

```mathematica
In[5]:= EdgeRules[CycleGraph[4]]
Out[5]= {1 -> 2, 2 -> 3, 3 -> 4, 4 -> 1}
```

The edge list keeps the kind of edge

```mathematica
In[6]:= EdgeList[CycleGraph[4]]
Out[6]= {1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 1}
```

A graph without edges

```mathematica
In[7]:= EdgeRules[Graph[{a, b, c}, {}]]
Out[7]= {}
```

Building a graph from the rules gives directed edges

```mathematica
In[8]:= Graph[EdgeRules[PathGraph[{1, 2, 3}]]] === Graph[{1 -> 2, 2 -> 3}]
Out[8]= True
```

Application: turn every edge around

```mathematica
In[9]:= Graph[Reverse /@ EdgeRules[Graph[{1 -> 2, 2 -> 3}]]]
Out[9]= Graph[<3 vertices, 2 edges>]
```

A table from child to parent

```mathematica
In[10]:= parent = Association[Reverse /@ EdgeRules[Graph[{root -> a, root -> b, a -> c}]]]
Out[10]= <|a -> root, b -> root, c -> a|>
```

The way from a leaf up to the root

```mathematica
In[11]:= NestWhileList[parent, c, # =!= root &]
Out[11]= {c, a, root}
```

One step along an edge, by replacement

```mathematica
In[12]:= 4 /. EdgeRules[Graph[{4 -> 2, 2 -> 1}]]
Out[12]= 2
```

Anything that is not a graph stays unevaluated

```mathematica
In[13]:= EdgeRules[{1, 2}]
Out[13]= EdgeRules[{1, 2}]
```

## Implementation notes

**Algorithm.** `builtin_edge_rules` checks that its argument is a valid graph (`graph_is_valid`), then goes through the stored edge list. For each edge it takes the two endpoints and puts them in a `Rule`, without looking at whether the head is `DirectedEdge` or `UndirectedEdge`. The order is the stored order, the same as in `EdgeList`.

**Data structures.** None apart from the resulting `List`. Vertices are shared with the graph by reference count, so large vertex expressions are not copied. No adjacency structure is built.

**Complexity / limits.** Linear in the number of edges. Takes exactly one argument; an argument that is not a valid graph leaves the call unevaluated. Edge weights and options of the graph do not appear in the result. `Protected`.

- `Protected`. A non-graph argument is left unevaluated.
- Undirected and directed edges both become rules, in `EdgeList` order.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [EdgeList](../../graphs/EdgeList/)

- Source: [`src/graph/gops_edit.c`](https://github.com/stblake/mathilda/blob/main/src/graph/gops_edit.c)
- Specification: [`docs/spec/builtins/graphs.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphs.md)
- Tests: [`tests/test_graph_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graph_ops.c)

## Notes & additional examples

### Notes

`EdgeRules[g]` gives the edges of `g` as a list of rules `u -> v`, in the order of `EdgeList[g]`. Directed and undirected edges both become plain rules, so the kind of edge is lost; use `EdgeList` to keep the `DirectedEdge` and `UndirectedEdge` heads. Edge weights are not included.

See also: `EdgeList`, `VertexList`, `AdjacencyList`.
