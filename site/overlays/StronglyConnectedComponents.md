### Worked examples

```mathematica
In[1]:= StronglyConnectedComponents[Graph[{1 -> 2, 2 -> 3, 3 -> 1, 3 -> 4}]]  (* The cycle 1, 2, 3 and the vertex 4, which has no way back *)
In[2]:= StronglyConnectedComponents[Graph[{1 -> 2, 2 -> 3, 3 -> 4}]]  (* Without cycles every vertex is its own component *)
In[3]:= StronglyConnectedComponents[Graph[{1, 2, 3}, {1 <-> 2}]]  (* An undirected edge can be followed both ways *)
In[4]:= WeaklyConnectedComponents[Graph[{1 -> 2, 2 -> 3, 3 -> 4}]]  (* With directions ignored the same path is one component *)
In[5]:= StronglyConnectedComponents[Graph[{1, 2}, {}]]  (* Isolated vertices *)
```

```mathematica
In[1]:= Length[StronglyConnectedComponents[Graph[{1 -> 2, 2 -> 3, 3 -> 1}]]] == 1  (* Every vertex reaches every other exactly when there is one component *)
In[2]:= calls = Graph[{"main" -> "parse", "parse" -> "expr", "expr" -> "term", "term" -> "expr", "main" -> "print"}]; Select[StronglyConnectedComponents[calls], Length[#] > 1 &]  (* Application: functions that call each other recursively *)
In[3]:= Sort[Sort /@ StronglyConnectedComponents[calls]] == Sort[Sort /@ StronglyConnectedComponents[Graph[Reverse /@ EdgeRules[calls]]]]  (* Turning all edges around does not change the components *)
In[4]:= StronglyConnectedComponents[{1 -> 2, 2 -> 1, 2 -> 3}]  (* A list of edges can stand for the graph *)
```

### Notes

Two vertices are in the same strongly connected component when each can be reached from the other along the directions of the edges. An undirected edge can be followed both ways, so for an undirected graph these are the ordinary connected components.

The argument is a graph or a list of edges. The components come out in the order in which the algorithm completes them: a component appears before those that lead to it.

See also: `ConnectedComponents`, `WeaklyConnectedComponents`, `ConnectedGraphQ`.
