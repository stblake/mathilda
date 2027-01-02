### Worked examples

```mathematica
In[1]:= Area[Disk[{0, 0}, r]]  (* A region: the disk of radius r *)
In[2]:= Area[Disk[{0, 0}, {a, b}]]  (* Two radii make an ellipse *)
In[3]:= Area[Disk[{0, 0}, 2, {0, Pi/3}]]  (* An angle range makes a sector *)
In[4]:= {Perimeter[Disk[{0, 0}, 1, {0, Pi}]], RegionCentroid[Disk[{0, 0}, 1, {0, Pi}]]}  (* The half disk *)
In[5]:= RegionMember[Disk[{1, 1}, 2], {{1, 2}, {1, 3}, {4, 4}}]  (* The boundary belongs to the disk *)
In[6]:= RegionMember[Disk[], {x, y}]  (* The condition for a symbolic point; Disk[] is the unit disk at the origin *)
```

```mathematica
In[1]:= Integrate[x^2 + y^2, Element[{x, y}, Disk[]]]  (* Integration over the disk *)
In[2]:= NIntegrate[Exp[-x^2 - y^2], Element[{x, y}, Disk[{0, 0}, 2]]]  (* The exact value is Pi (1 - E^-4) *)
In[3]:= NMinimize[{x + y, Element[{x, y}, Disk[]]}, {x, y}]  (* A disk as the constraint of an optimization *)
```

```mathematica
In[1]:= Graphics[{Red, Disk[{0, 0}, 1], Blue, Disk[{2, 0}, {1, 1/2}]}]  (* A graphics primitive: a filled disk and a filled ellipse *)
In[2]:= Disk[{0, 0}, 3]  (* On its own it stays as written *)
```

### Notes

`Disk` is a filled disk. It is used in two ways: as a primitive inside `Graphics`, and as a region in geometry, integration and optimization.

| form | meaning |
|---|---|
| `Disk[]` | unit disk at the origin |
| `Disk[{x, y}]` | unit disk at `{x, y}` |
| `Disk[{x, y}, r]` | disk of radius `r` |
| `Disk[{x, y}, {a, b}]` | ellipse with half axes `a` and `b` along the coordinate axes |
| `Disk[{x, y}, r, {t1, t2}]` | sector from angle `t1` to `t2`, in radians |

`Area`, `Perimeter`, `RegionMeasure`, `RegionCentroid` and `RegionMember` read it. A malformed disk, for example one with a center in three dimensions, stays unevaluated in them. `Circle` takes the same arguments and is only the boundary curve; `Ball` works in any dimension.
