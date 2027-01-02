### Worked examples

```mathematica
In[1]:= MixedGraphQ[Graph[{1, 2, 3}, {1 -> 2, 2 <-> 3}]]  (* One directed and one undirected edge *)
In[2]:= MixedGraphQ[CycleGraph[3]]  (* All edges undirected *)
In[3]:= MixedGraphQ[Graph[{1, 2}, {1 -> 2}]]  (* All edges directed *)
In[4]:= MixedGraphQ[Graph[{1, 2}, {}]]  (* No edges at all *)
In[5]:= MixedGraphQ["text"]  (* False, not unevaluated, for anything that is not a graph *)
```

```mathematica
In[1]:= streets = Graph[{a, b, c, d}, {DirectedEdge[a, b], DirectedEdge[b, c], UndirectedEdge[c, d], UndirectedEdge[d, a]}]; MixedGraphQ[streets]  (* Application: a street map with one-way and two-way streets *)
In[2]:= Counts[Head /@ EdgeList[streets]]  (* The same answer from the edge list: both kinds occur *)
In[3]:= {DirectedGraphQ[streets], UndirectedGraphQ[streets]}  (* A mixed graph is neither directed nor undirected *)
In[4]:= StronglyConnectedComponents[streets]  (* Two-way streets can be used in both directions, so every place can be reached from every other *)
```

### Notes

`MixedGraphQ[g]` is `True` when `g` has at least one directed and at least one undirected edge. It is `False` for a graph without edges and for anything that is not a graph.

Some functions are defined only for graphs of one kind and stay unevaluated on a mixed graph, among them `LineGraph` and `FindSpanningTree`. Use `MixedGraphQ` to test for that.

See also: `DirectedGraphQ`, `UndirectedGraphQ`, `GraphQ`.
