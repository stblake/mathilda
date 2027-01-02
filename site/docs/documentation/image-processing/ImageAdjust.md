# ImageAdjust

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ImageAdjust[image, c]`**

is ImageAdjust\[image, {c, 0}\]. ImageAdjust\[image\] stretches to the full range: the darkest pixel becomes exactly 0 and the brightest exactly 1. It is IDEMPOTENT, a second stretch being the identity. A constant image has no range to stretch and comes back unchanged, since dividing by zero is not the answer and mapping the single value to either end would be arbitrary. ImageAdjust\[image, {c, b}\] and \[image, {c, b, g}\] apply contrast c, brightness b and gamma g by a curve stated here rather than inferred: v' = (v - 1/2)(1 + c) + 1/2 + b, clipped to \[0, 1\], then raised to the power 1/g. Contrast pivots about mid-grey so it does not also shift brightness; clipping precedes gamma because a negative base has no real power. This curve is Mathilda's documented choice, not a claim of bit-compatibility with Mathematica. Accepts volumes as well as planes.

## Examples (39)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (6)

```mathematica
In[1]:= ImageData[ImageAdjust[Image[{{0.25, 0.5}, {0.5, 0.75}}]]]
Out[1]= {{0.0, 0.5}, {0.5, 1.0}}

In[2]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[3]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[4]:= ImageAdjust[chk]
Out[4]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3aMQ6EMBAEwV7E/79sXkDgxARUxyeS0m1gzVSrjdba+nkzk++/d6VPAwAAgAAAEAAAAgBAAP7V7W3n2+/7BzhBAAQAgAAAEAAAAgBAB5vsgrILcoIEAIAAABAAAAIAQACyC8rbjl2QEyQAAAQAgAAAEAAAApBdkLcduyAnSAAACAAAAQAgAAAEILugvB3ZBTlBAgBAAAAIAAABACAA2QX5vn+AEyQAAAQAgAAAEAAAApBdUHZBcoIACAAAAQAgAAAEAIAO9QC292S1XLLeOgAAAABJRU5ErkJggg==)

```mathematica
In[5]:= ImageAdjust[disk]
Out[5]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3ciw2AIBBEwT1j/y1jFSuQzKvAODlC8DNJVrStxy0AAEAAAAgAAAEAIAAABACAAAAQAADq9p52QWt1H9DNjAkQAAACAEDJtN8Lau9q6jeovGsyAZYgAAIAQAAACAAAAQCgXHgWdPuZz64zIhNgCQIgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIDiGzHfiAkAAAEAIAAABACAAABQzj0Lir8mmgBLkAAAEAC7IJkAAAIAQAAACAAAAQAAQAAACAAAAQCgv/sAoIQVtzrUII4AAAAASUVORK5CYII=)

```mathematica
In[6]:= ImageDimensions[ImageAdjust[chk]]
Out[6]= {16, 16}
```

### Scope (20)

```mathematica
In[7]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[8]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[9]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[10]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[11]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];

In[12]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[13]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[14]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[15]:= volb = Image3D[Table[N[Boole[x <= 6 && y <= 5]], {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];
```

```mathematica
In[16]:= ImageAdjust[ramp]
Out[16]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAApUlEQVR42u3RsREAIAACMXQD9h9WF7DUs8mXlGQkWTnUNvb3+4y+BgAAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAABwAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAHSnDc/nBLwpGNv4AAAAAElFTkSuQmCC)

```mathematica
In[17]:= ImageAdjust[zone]
Out[17]= -Image-
```

![32x32 result](data:image/png;base64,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)

```mathematica
In[18]:= ImageAdjust[noise]
Out[18]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAACQ0lEQVR42u3dIWwCURCE4WsVDo9DHuCQaCQOjUSikTgSHBKNRKJxSDQSSZA45NY0DaJNQ1rCzc5/ijSUXELmy74h997bYrGI4vNqt9vFd69brdbX606nU/z2/p/ec/85j/7v/d/Lsnzq/Tz6mX+5n/eC66UXX8CLr7fL5RJViuQziPgLfc++HxIAQeYE9fv9qFIk/4uIV01rj94PCYAgc4LW63VUKZLPno6qxiYJgCBzgoqiCOXFjjqbJACCzAkajUahttjJVE2TAAgyJ2i320VVfy1yqKZJAASZE9RoNKKqvxY5VNMkAILMCZpOp5GxY1FhkwRAkDlBx+Mxsix2FNkkARBkTlC32w3lxY56NU0CIMicoOVyGQoPMmStpkkABJkTdL1eQ+FBhqzVNAmAIHOCBoNBKDzIkLWaJgEQZE7QZrOJjIsdFTZJAASZE1Sr1SLLYkexmiYBEGRO0Hg8DrU9djJNayQAgswJ2u/3obbHTqZqmgRAkDlBzWYz1PbYyVRNkwAIMidoNpuF8iSjXk2TAAgyJ+h0OkXGxY5KNU0CIMicoF6vF8rbv6tPayQAgswJWq1Wobz9u/q0RgIgyJyg2+0Wytu/q1fTJACCzAkaDoeRZZJRrKZJAASZE7TdbkN5klGvpkkABJkTVK/XI8vJpIrTGgmAIHOCJpNJZDmZVHFaIwEQZE7Q4XCILCeTKlbTJACCzAkqyzLlgc4q1TQJgCBzgubzeZoDnRWraRIAQeYEnc/nyHIyqWI1TQIgyPv6AA8iRULG/PIYAAAAAElFTkSuQmCC)

```mathematica
In[19]:= ImageAdjust[rgb]
Out[19]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAuklEQVR42u3WwQ0AEBREwSUaUK3yacCROJh3dDTZ5JdkzOzqiff77zV6GgAAAATg31r3BxYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAAAJAryAIEAIAAAJAryAIEAIAAAJAryAIEAIAAAJAryAIEAIAAANDJFiK5BFKGc52SAAAAAElFTkSuQmCC)

```mathematica
In[20]:= ImageAdjust[sky]
Out[20]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAAmUlEQVR42u3ZwQ0AERgFYSsO27lCFYADV1uGWN+UYDJ5+eOpJa+AbURPQAAB2Edq4/UKCiAABNy6AdMGKIAAEGADoAACQIANgAIIAAH+A6AAAkCAOwAKIAAE/HUDug1QAAEgwB0ABRAAAvwHQAEEgAB3ABRAAAiwAVAAASDABkABBIAA/wFQAAEgwB0ABRAAAmwAFEAACDiVD3d5IOXpaprfAAAAAElFTkSuQmCC)

```mathematica
In[21]:= ImageAdjust[bit]
Out[21]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3asQ2AMAwAwTdi/5XNDGmg4L5GaU64sDy7ux00Myefd/j8796/0qcBAABAAAAIAAABACAA/2qqtdv57n1/gBEEQAAACAAAAQAgAAD0YrfdTu6CjCABACAAAAQAgAAAEIDcBWW3k7sgI0gAAAgAAAEAIAAABCB3QdntuAsyggQAgAAAEAAAAgBAAHIXZHfkLsgIEgAAAgBAAAAIAAAByF2Q9/0BRpAAABAAAAIAQAAACEDugnIXJCMIgAAAEAAAAgBAAADopR6fA2WxoEgxUAAAAABJRU5ErkJggg==)

```mathematica
In[22]:= ImageAdjust[byte]
Out[22]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA/ElEQVR42u3ZMQ7CMBQEURMh243d+P5nhQvQEIGieN+Uv8woq1HyWGu9ygdaa8X9//ej4FIIIIAAEJDLc4yhRn54772rIBMEAggAASoosGp8CzJBIIAAEKCCMqtGBZkgEEAACFBBmVWjgkwQCCAABKggtaOCTBAIIAAEqKCcqlFBJggEEAAC0ipI1aggEwQCCAABe1SQqlFBJggEEAAC9q6gOacaUUEmCAQQAAJ8C1IpKsgEgQACQIAKcj9xr7WqIBMEAggAASoosGq+fZ7eABNEAAggACpoj6rxR8wEgQACQIAKyqwaFWSCQAABIEAFZVaNCjJBIIAAEHAT3oDuGGMrXJaMAAAAAElFTkSuQmCC)

```mathematica
In[23]:= ImageAdjust[vol]
Out[23]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[24]:= ImageAdjust[volb]
Out[24]= -Image-
```

![12x10x8 volume](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQQAAAEECAYAAADOCEoKAAADTElEQVR42u3csW2DUBSGUWylpIss78AAbMKUDOAdGICe0kpLjVJFSuEkiuLAg/+czp15WJ+ub/GqCgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAgIM4OYJtzfP89vlzXdcXp4IgBEfgEWFAEMIjIAoIggAIA4IgAsKAIAiAMCAIIiAKCIIACAOCIALCgCCIgDAgCAIgCgiCCAgDgiAAwoAgiIAwIAgCIAoIgggIA4IgAsKAIAgAwkB5QRABUWBb5xK+xDAMdzEoI8jegyAUYRzHZRzHxSsRBgRBGIQBQfg+DF6P3Q6CYFowLSAIwiAMCIIwCAOCYL9gv4AgmBZMCwiCMAgDgiAMwoAg2C9gvyAIpgVMC4IgDAiDIAgDwiAI9gvYLwiCaQHTQoCX1Af/iELTNGc/g/XdbrdXpyAIwiAACMI+wiAKIiAImBaq513S2ve9/YwgCIMpoKrEQBCEwV8BBMF+QQAQBNNCzLQgAoJAcBgEAEEID4MIIAjB+wUBQBDCpwURQBDCwyACCEJwGAQAQQjfL4gAghA8LQgAghAeBhFAEILDIAAIQvh+QQSo3KmIS18RBEAQAEEABAEQBEAQAEEABAEQBEAQAEEABAEQBABBAAQBEARAEABBAAQBEARAEABBAAQBEAQgLAht2169ChAEUQBB+DoKwgCCIAwgCMIAgmC/AIJgWgBBEAYQBGEAQbBfAEEwLYAgCAMIgjCAINgvgCCYFkAQhAEEQRgg1Sn54YdhuG/9HaZpuqSef9d1buwSBGFIDoIICIIwBAdBAARBGMKDIAKCIArBQRAAQRCG8CCIgCAIQ3AQBEAQWCEMJQdBBASBlaNQUhAEAEHYOAxbB0EEEISCwrBFEEQAQSg0DGsEQQAQhJ1E4b+CIAIIwg7D8KwgCACCcIAw/CUIIoAgHCwMvwmCACAIB4/CT0EQAQQhKAyPgiACEBqGvu8XJwEAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABwEO/6wz5ImEeYTQAAAABJRU5ErkJggg==)

```mathematica
In[25]:= ImageChannels[ImageAdjust[rgb]]
Out[25]= 3

In[26]:= ImageDimensions[ImageAdjust[vol]]
Out[26]= {12, 10, 8}
```

### Applications (4)

```mathematica
In[27]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[28]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[29]:= Binarize[ImageAdjust[zone]]
Out[29]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABhklEQVR42u3dS3IDIQyEYU0q97+yvMkim1TsYUA8vj6Aa6Cr/xIYxJWZGT+6rivu6tfPbKse8/MVVCoGVKcqIhJ26nAkARAEQVmNmpY4z4bNT8ciARAEQTkqqiNRMwOa3hmvBEDQ2fpevarp/c29qyYJgCBVUD4RtxWxM7JS+mt+JACCDkdQNuTqBOz0xpEEQJCFGOw0YqQFRxIAQRBkW7hwjBIAQRZiWRHhGc4UzTAuCYAgVdA2Z3JavqeqUpIACIIgez6Fe0QSAEEQdFTlM1tFJAEQxABiAAOIAQwgBjCAGMAAYgADiAEMIAYwgBjAAGJA+FM+iu9SrXhSWgIgiG4jaIaTw3HADXoJgCAIWu52+U7XVyWAAeGa6kyxXfGmvGYdEETbNOs4YdGnZRkE0W0E2SN6tlqTAAjSO1rvaL2jIYh2esRnJxz1ngcJgCALsWGxPe0dMQmAIPKaqtdUiQHelPemvPb1EET/ngt6Klaw8/78SAAEQVD2XBytiKaRY5cACDpbL2aWpKtN53olAAAAAElFTkSuQmCC)

```mathematica
In[30]:= Dilation[ImageAdjust[disk], 1]
Out[30]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3dAQqEMAxFwR/x/leOl9A20nkXEBxSShbcStLRti6vAAAAAQAgAAAEAIAAANC67l0P7p61gqoqE+AIEgAAAnBS9dYvYtNuNX+5NZkARxAAAQAgAAAEAIAAAFAG74JO2/l8vSMyAY4gAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAIrvBflekAAAEAAAAgBAAAAIAABl3S4o/kHDBDiCBACAALgFyQQAEAAAAgBAAAAIAAABmNgDNvgVt7gWgnMAAAAASUVORK5CYII=)

### Properties & Relations (4)

```mathematica
In[31]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[32]:= ImageDimensions[ImageAdjust[chk]] === ImageDimensions[chk]
Out[32]= True

In[33]:= Max[Flatten[ImageData[ImageAdjust[chk]]]] <= 1.0
Out[33]= True

In[34]:= Min[Flatten[ImageData[ImageAdjust[chk]]]] >= 0.0
Out[34]= True
```

### Neat Examples (2)

```mathematica
In[35]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[36]:= ImageAdjust[zone]
Out[36]= -Image-
```

![32x32 result](data:image/png;base64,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)

### Applications (3)

```mathematica
In[37]:= ImageData[ImageAdjust[Image[{{0.2, 0.6}}]]]
Out[37]= {{0.0, 1.0}}

In[38]:= ImageData[ImageAdjust[Image[{{0.5, 0.5}}]]]
Out[38]= {{0.5, 0.5}}

In[39]:= ImageData[ImageAdjust[Image[{{0.5}}], {0, 0.2}]]
Out[39]= {{0.7}}
```

## Implementation notes

**Algorithm.** `builtin_imageadjust` has two modes. `ImageAdjust[image]` is a
**full-range stretch**: it finds the min `lo` and max `hi` over the whole buffer
and maps `v -> (v − lo)/(hi − lo)`, so the darkest pixel becomes exactly `0` and
the brightest exactly `1`. It is idempotent (a second stretch is the identity),
and a constant image has `span = 0` and is returned unchanged — dividing by zero
is not the answer and mapping the single value to either end would be arbitrary.
`ImageAdjust[image, {c, b}]` and `ImageAdjust[image, {c, b, g}]` apply contrast
`c`, brightness `b` and gamma `g` by a stated curve: `v' = (v − 1/2)(1 + c) + 1/2
+ b`, clipped to `[0, 1]`, then raised to the power `1/g`. Contrast pivots about
mid-grey so a contrast change does not also shift brightness; clipping precedes
gamma because a negative base has no real power; a non-positive gamma is rejected
(not a curve). This curve is Mathilda's documented choice, not a claim of
bit-compatibility with Mathematica. Both ranks are handled — a volume is loaded
with `image3d_load` and rebuilt with `image3d_build_real`.

**Data structures.** One flat unit-scale `double` buffer (`image_load` /
`image3d_load`) mutated in place and rebuilt as a `"Real"` image. No histogram and
no second buffer — the stretch is a single min/max pass then a linear map; the
parametric form is a single per-element pass.

**Complexity / limits.** `O(n)` where `n = width · height · channels` (× depth) —
one pass for min/max and one to apply the map. The parametric curve is applied
across all channels uniformly.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [ImageLevels](../../image-processing/ImageLevels/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`ImageAdjust[image]` stretches to the full range: the darkest pixel becomes
exactly `0` and the brightest exactly `1`. It is idempotent — a second stretch is
the identity — and a constant image has no range to stretch and comes back
unchanged, since dividing by zero is not the answer.

`ImageAdjust[image, {c, b}]` and `[image, {c, b, g}]` apply contrast `c`,
brightness `b` and gamma `g` by the stated curve `v' = (v − 1/2)(1 + c) + 1/2 +
b`, clipped to `[0, 1]`, then raised to the power `1/g`. Contrast pivots about
mid-grey so it does not also shift brightness; clipping precedes gamma because a
negative base has no real power. This curve is Mathilda's documented choice, not
a claim of bit-compatibility with Mathematica. It accepts volumes as well as
planes.
