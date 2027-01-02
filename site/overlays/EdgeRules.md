### Worked examples

```mathematica
In[1]:= EdgeRules[Graph[{1 -> 2, 2 -> 3, 3 -> 1, 3 -> 4}]]  (* The edges as rules *)
In[2]:= EdgeRules[CycleGraph[4]]  (* Undirected edges become rules too *)
In[3]:= EdgeList[CycleGraph[4]]  (* The edge list keeps the kind of edge *)
In[4]:= EdgeRules[Graph[{a, b, c}, {}]]  (* A graph without edges *)
```

```mathematica
In[1]:= Graph[EdgeRules[PathGraph[{1, 2, 3}]]] === Graph[{1 -> 2, 2 -> 3}]  (* Building a graph from the rules gives directed edges *)
In[2]:= Graph[Reverse /@ EdgeRules[Graph[{1 -> 2, 2 -> 3}]]]  (* Application: turn every edge around *)
In[3]:= parent = Association[Reverse /@ EdgeRules[Graph[{root -> a, root -> b, a -> c}]]]  (* A table from child to parent *)
In[4]:= NestWhileList[parent, c, # =!= root &]  (* The way from a leaf up to the root *)
In[5]:= 4 /. EdgeRules[Graph[{4 -> 2, 2 -> 1}]]  (* One step along an edge, by replacement *)
In[6]:= EdgeRules[{1, 2}]  (* Anything that is not a graph stays unevaluated *)
```

### Notes

`EdgeRules[g]` gives the edges of `g` as a list of rules `u -> v`, in the order of `EdgeList[g]`. Directed and undirected edges both become plain rules, so the kind of edge is lost; use `EdgeList` to keep the `DirectedEdge` and `UndirectedEdge` heads. Edge weights are not included.

See also: `EdgeList`, `VertexList`, `AdjacencyList`.
