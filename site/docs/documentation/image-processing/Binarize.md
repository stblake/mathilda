# Binarize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Binarize[image]`**

thresholds image by Otsu's method (see FindThreshold), giving a "Bit" image (a one-level image, which Otsu cannot split, at 0.5). Binarize\[image, {t1, t2}\] gives 1 for values in \[t1, t2\]. Binarize\[image, t\] thresholds at t. A pixel STRICTLY ABOVE the threshold becomes 1, so a pixel exactly at it becomes 0 -- which matters, because "above" and "at or above" differ on exactly the pixels a threshold was chosen to sit between. A colour image is reduced to luminance first.

## Examples (41)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (5)

```mathematica
In[1]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[2]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[3]:= Binarize[chk]
Out[3]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3aMQ6EMBAEwV7E/79sXkDgxARUxyeS0m1gzVSrjdba+nkzk++/d6VPAwAAgAAAEAAAAgBAAP7V7W3n2+/7BzhBAAQAgAAAEAAAAgBAB5vsgrILcoIEAIAAABAAAAIAQACyC8rbjl2QEyQAAAQAgAAAEAAAApBdkLcduyAnSAAACAAAAQAgAAAEILugvB3ZBTlBAgBAAAAIAAABACAA2QX5vn+AEyQAAAQAgAAAEAAAApBdUHZBcoIACAAAAQAgAAAEAIAO9QC292S1XLLeOgAAAABJRU5ErkJggg==)

```mathematica
In[4]:= Binarize[disk]
Out[4]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3ciw2AIBBEwT1j/y1jFSuQzKvAODlC8DNJVrStxy0AAEAAAAgAAAEAIAAABACAAAAQAADq9p52QWt1H9DNjAkQAAACAEDJtN8Lau9q6jeovGsyAZYgAAIAQAAACAAAAQCgXHgWdPuZz64zIhNgCQIgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIDiGzHfiAkAAAEAIAAABACAAABQzj0Lir8mmgBLkAAAEAC7IJkAAAIAQAAACAAAAQAAQAAACAAAAQCgv/sAoIQVtzrUII4AAAAASUVORK5CYII=)

```mathematica
In[5]:= ImageDimensions[Binarize[chk]]
Out[5]= {16, 16}
```

### Scope (22)

```mathematica
In[6]:= ImageData[Binarize[Image[{{0.4, 0.5, 0.6}}], 0.5], "Bit"]
Out[6]= {{0, 0, 1}}

In[7]:= ImageData[Binarize[Image[{{0.2,0.2,0.8,0.8},{0.2,0.2,0.8,0.8}}]], "Bit"]
Out[7]= {{0, 0, 1, 1}, {0, 0, 1, 1}}

In[8]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[9]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[10]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[11]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[12]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];

In[13]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[14]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[15]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[16]:= volb = Image3D[Table[N[Boole[x <= 6 && y <= 5]], {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];
```

```mathematica
In[17]:= Binarize[ramp]
Out[17]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAnklEQVR42u3RAQ0AIAzAsIF/z0fHSadgSU81LW5m9X43AQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAfNADz+cEvFVzMuUAAAAASUVORK5CYII=)

```mathematica
In[18]:= Binarize[zone]
Out[18]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABhklEQVR42u3dS3IDIQyEYU0q97+yvMkim1TsYUA8vj6Aa6Cr/xIYxJWZGT+6rivu6tfPbKse8/MVVCoGVKcqIhJ26nAkARAEQVmNmpY4z4bNT8ciARAEQTkqqiNRMwOa3hmvBEDQ2fpevarp/c29qyYJgCBVUD4RtxWxM7JS+mt+JACCDkdQNuTqBOz0xpEEQJCFGOw0YqQFRxIAQRBkW7hwjBIAQRZiWRHhGc4UzTAuCYAgVdA2Z3JavqeqUpIACIIgez6Fe0QSAEEQdFTlM1tFJAEQxABiAAOIAQwgBjCAGMAAYgADiAEMIAYwgBjAAGJA+FM+iu9SrXhSWgIgiG4jaIaTw3HADXoJgCAIWu52+U7XVyWAAeGa6kyxXfGmvGYdEETbNOs4YdGnZRkE0W0E2SN6tlqTAAjSO1rvaL2jIYh2esRnJxz1ngcJgCALsWGxPe0dMQmAIPKaqtdUiQHelPemvPb1EET/ngt6Klaw8/78SAAEQVD2XBytiKaRY5cACDpbL2aWpKtN53olAAAAAElFTkSuQmCC)

```mathematica
In[19]:= Binarize[noise]
Out[19]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABIElEQVR42u3bQQoCMRAF0Yp4/yvHCwgzK5s4r9YSGKSL/uFn7b13F6y1rn7SjWOc84VXGMUfMMybImbPMQEU9GxWtSli7hwTQEEP34L+abRP/BYTQEG2oG2TmTvHBFCQuyCKGDzHBFCQIEYRghgFQRATxEBBgpir6fSCKAhDQcwmk14QBUEvKL0gUJBeEEUIYhQEDzQEMVCQIOZqOr0gCoJeUHpBoCC9IKpJL4iCoBeUBxqgIEGMagQxCoIgdujVtAmgIFuQTSa9IAqCXlB6QaAgQYwiBDEKgiAmiIGCBDFX03pBFITfBTGbTHpBFAS9oPSCQEF6QRQhiFEQPNAQxEBBgpirab0gCoJeUHpBoCC9IKpJL4iCoBeUBxqgoNP5AOQ0Is79Ft8wAAAAAElFTkSuQmCC)

```mathematica
In[20]:= Binarize[rgb]
Out[20]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3YwQ3CQBAEwQaRf8pHBDyNLU11CFday5pXddLPzrn2ed6e+N4AAAAgALt9PMF//nZcgE+QAAAQAAACAEAAAAhAtqBWNh8X4BMkAAAEAIAAABAAAAKQLaiVzccFABAAAAIAQAAACAAAAcgW1Mrm4wIACAAAAQAgAAAEAIAAZAtqZfNxAQAEAIAAABAAAAIAQACyBbWy+bgAAAIAQAAACAAAAQAgAA1vQWubjwsAIAAABACAAAAQAAAC0MAWZPNxAQAEAIAAPLIvVPYctP+7jrcAAAAASUVORK5CYII=)

```mathematica
In[21]:= Binarize[sky]
Out[21]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAAeklEQVR42u3bwQkAMAwDMaf77+wO0UcJ6EaI8DPTttG3jhMAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAADovUniP8ACAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACsLsLu7cFen7tdRUAAAAASUVORK5CYII=)

```mathematica
In[22]:= Binarize[bit]
Out[22]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3asQ2AMAwAwTdi/5XNDGmg4L5GaU64sDy7ux00Myefd/j8796/0qcBAABAAAAIAAABACAA/2qqtdv57n1/gBEEQAAACAAAAQAgAAD0YrfdTu6CjCABACAAAAQAgAAAEIDcBWW3k7sgI0gAAAgAAAEAIAAABCB3QdntuAsyggQAgAAAEAAAAgBAAHIXZHfkLsgIEgAAAgBAAAAIAAAByF2Q9/0BRpAAABAAAAIAQAAACEDugnIXJCMIgAAAEAAAAgBAAADopR6fA2WxoEgxUAAAAABJRU5ErkJggg==)

```mathematica
In[23]:= Binarize[byte]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA20lEQVR42u3Z0QmAQAxEwUTsv+XYgx8eZueV4JBjwa6qKR3r8gkAABAAADrT7RN808y4AE+QAAAQACto8apxAZ4gAQAgAFZQ5qpxAZ4gAQAgAFZQ5qpxAZ4gAQAgAFZQ5qpxAQAEAIAAWEGZq8YFABAAAAJgBVk7LgCAAAAQgE0ryKpxAQAEAIAA7FhBVo0LACAAAAQAgAAAEAAAAlD+iOlV3e0CPEECAEAArKDAVeMCPEECAEAArKDMVeMCPEECAEAArKDMVeMCAAgAAAGwgjJXjQsAIAAABOAnPYORHM8MJ+zlAAAAAElFTkSuQmCC)

```mathematica
In[24]:= Binarize[vol]
Out[24]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[25]:= Binarize[volb]
Out[25]= -Image-
```

![12x10x8 volume](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQQAAAEECAYAAADOCEoKAAADTElEQVR42u3csW2DUBSGUWylpIss78AAbMKUDOAdGICe0kpLjVJFSuEkiuLAg/+czp15WJ+ub/GqCgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAgIM4OYJtzfP89vlzXdcXp4IgBEfgEWFAEMIjIAoIggAIA4IgAsKAIAiAMCAIIiAKCIIACAOCIALCgCCIgDAgCAIgCgiCCAgDgiAAwoAgiIAwIAgCIAoIgggIA4IgAsKAIAgAwkB5QRABUWBb5xK+xDAMdzEoI8jegyAUYRzHZRzHxSsRBgRBGIQBQfg+DF6P3Q6CYFowLSAIwiAMCIIwCAOCYL9gv4AgmBZMCwiCMAgDgiAMwoAg2C9gvyAIpgVMC4IgDAiDIAgDwiAI9gvYLwiCaQHTQoCX1Af/iELTNGc/g/XdbrdXpyAIwiAACMI+wiAKIiAImBaq513S2ve9/YwgCIMpoKrEQBCEwV8BBMF+QQAQBNNCzLQgAoJAcBgEAEEID4MIIAjB+wUBQBDCpwURQBDCwyACCEJwGAQAQQjfL4gAghA8LQgAghAeBhFAEILDIAAIQvh+QQSo3KmIS18RBEAQAEEABAEQBEAQAEEABAEQBEAQAEEABAEQBABBAAQBEARAEABBAAQBEARAEABBAAQBEAQgLAht2169ChAEUQBB+DoKwgCCIAwgCMIAgmC/AIJgWgBBEAYQBGEAQbBfAEEwLYAgCAMIgjCAINgvgCCYFkAQhAEEQRgg1Sn54YdhuG/9HaZpuqSef9d1buwSBGFIDoIICIIwBAdBAARBGMKDIAKCIArBQRAAQRCG8CCIgCAIQ3AQBEAQWCEMJQdBBASBlaNQUhAEAEHYOAxbB0EEEISCwrBFEEQAQSg0DGsEQQAQhJ1E4b+CIAIIwg7D8KwgCACCcIAw/CUIIoAgHCwMvwmCACAIB4/CT0EQAQQhKAyPgiACEBqGvu8XJwEAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABwEO/6wz5ImEeYTQAAAABJRU5ErkJggg==)

```mathematica
In[26]:= ImageChannels[Binarize[rgb]]
Out[26]= 1

In[27]:= ImageDimensions[Binarize[vol]]
Out[27]= {12, 10, 8}
```

### Applications (4)

```mathematica
In[28]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[29]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[30]:= Binarize[Binarize[zone]]
Out[30]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABhklEQVR42u3dS3IDIQyEYU0q97+yvMkim1TsYUA8vj6Aa6Cr/xIYxJWZGT+6rivu6tfPbKse8/MVVCoGVKcqIhJ26nAkARAEQVmNmpY4z4bNT8ciARAEQTkqqiNRMwOa3hmvBEDQ2fpevarp/c29qyYJgCBVUD4RtxWxM7JS+mt+JACCDkdQNuTqBOz0xpEEQJCFGOw0YqQFRxIAQRBkW7hwjBIAQRZiWRHhGc4UzTAuCYAgVdA2Z3JavqeqUpIACIIgez6Fe0QSAEEQdFTlM1tFJAEQxABiAAOIAQwgBjCAGMAAYgADiAEMIAYwgBjAAGJA+FM+iu9SrXhSWgIgiG4jaIaTw3HADXoJgCAIWu52+U7XVyWAAeGa6kyxXfGmvGYdEETbNOs4YdGnZRkE0W0E2SN6tlqTAAjSO1rvaL2jIYh2esRnJxz1ngcJgCALsWGxPe0dMQmAIPKaqtdUiQHelPemvPb1EET/ngt6Klaw8/78SAAEQVD2XBytiKaRY5cACDpbL2aWpKtN53olAAAAAElFTkSuQmCC)

```mathematica
In[31]:= Dilation[Binarize[disk], 1]
Out[31]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3dAQqEMAxFwR/x/leOl9A20nkXEBxSShbcStLRti6vAAAAAQAgAAAEAIAAANC67l0P7p61gqoqE+AIEgAAAnBS9dYvYtNuNX+5NZkARxAAAQAgAAAEAIAAAFAG74JO2/l8vSMyAY4gAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAIrvBflekAAAEAAAAgBAAAAIAABl3S4o/kHDBDiCBACAALgFyQQAEAAAAgBAAAAIAAABmNgDNvgVt7gWgnMAAAAASUVORK5CYII=)

### Properties & Relations (4)

```mathematica
In[32]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[33]:= ImageDimensions[Binarize[chk]] === ImageDimensions[chk]
Out[33]= True

In[34]:= Max[Flatten[ImageData[Binarize[chk]]]] <= 1.0
Out[34]= True

In[35]:= Min[Flatten[ImageData[Binarize[chk]]]] >= 0.0
Out[35]= True
```

### Neat Examples (2)

```mathematica
In[36]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[37]:= Binarize[zone]
Out[37]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABhklEQVR42u3dS3IDIQyEYU0q97+yvMkim1TsYUA8vj6Aa6Cr/xIYxJWZGT+6rivu6tfPbKse8/MVVCoGVKcqIhJ26nAkARAEQVmNmpY4z4bNT8ciARAEQTkqqiNRMwOa3hmvBEDQ2fpevarp/c29qyYJgCBVUD4RtxWxM7JS+mt+JACCDkdQNuTqBOz0xpEEQJCFGOw0YqQFRxIAQRBkW7hwjBIAQRZiWRHhGc4UzTAuCYAgVdA2Z3JavqeqUpIACIIgez6Fe0QSAEEQdFTlM1tFJAEQxABiAAOIAQwgBjCAGMAAYgADiAEMIAYwgBjAAGJA+FM+iu9SrXhSWgIgiG4jaIaTw3HADXoJgCAIWu52+U7XVyWAAeGa6kyxXfGmvGYdEETbNOs4YdGnZRkE0W0E2SN6tlqTAAjSO1rvaL2jIYh2esRnJxz1ngcJgCALsWGxPe0dMQmAIPKaqtdUiQHelPemvPb1EET/ngt6Klaw8/78SAAEQVD2XBytiKaRY5cACDpbL2aWpKtN53olAAAAAElFTkSuQmCC)

### Applications (4)

```mathematica
In[38]:= Binarize[Image[{{0.1, 0.9}, {0.8, 0.2}}]]
Out[38]= -Image-
```

![2x2 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAADAAAAAwCAYAAABXAvmHAAAAUElEQVR42u3YwQkAIAwEwYvYf8uxiqDCbAGB4X6pJJ3BukfPZ+XzAAAAAAAAAAAAAAAAAAAAAO60p/82VWUBAAAAAAAAAAAAAAAAAAAAgPc6ZJ4HXr3O7/wAAAAASUVORK5CYII=)

```mathematica
In[39]:= ImageData[Binarize[Image[{{0.1, 0.9}, {0.8, 0.2}}]]]
Out[39]= {{0.0, 1.0}, {1.0, 0.0}}

In[40]:= ImageData[Binarize[Image[{{0.1, 0.4, 0.9}}], 0.5]]
Out[40]= {{0.0, 0.0, 1.0}}

In[41]:= ImageType[Binarize[Image[{{0.2, 0.9}, {0.8, 0.1}}]]]
Out[41]= "Bit"
```

## Implementation notes

**Algorithm.** `builtin_binarize` thresholds an image into a `"Bit"` image.
`Binarize[image]` chooses the threshold by Otsu's method (`img_otsu`, see
`FindThreshold`); `Binarize[image, t]` uses the explicit level `t`. A colour
image is reduced to a Rec. 601 luminance plane first (`img_grey_plane`). The
decision is **strictly above**: a pixel with value `> t` becomes `1`, so a pixel
exactly *at* `t` becomes `0`. That boundary matters because "above" and "at or
above" differ on exactly the pixels a threshold was chosen to sit between, and a
test pins it. The mask is built by `bit_image_from_mask` (shared with
`LocalAdaptiveBinarize`, so the two cannot disagree on the output type) into an
`Image[..., "Bit"]`, typed `"Bit"` rather than `"Real"` because the result is
binary *by construction* — a later `ImageData` scales nothing and the image
reports its binary nature. A volume takes the rank-3 path (`binarize3_run`). With
the default (Otsu) threshold, a degenerate single-value image declines, since no
threshold splits one cluster.

**Data structures.** A flat luminance `double` plane and an `unsigned char` 0/1
mask of `width · height`, packed into a `"Bit"` image buffer
(`image_build_bit`). No multi-channel buffer survives — binarisation collapses to
one plane.

**Complexity / limits.** `O(width · height)` for the threshold comparison, plus
`O(width · height + bins)` for an Otsu default. With an explicit `t` it never
declines; with the default it declines on a single-value image.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [Protected](../../expression-information/Protected/)

- N. Otsu, *A threshold selection method from gray-level histograms*, IEEE Trans. Systems, Man, and Cybernetics **9** (1979) 62-66.
- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`Binarize[image]` thresholds by Otsu's method (see `FindThreshold`), giving a
`"Bit"` image; `Binarize[image, t]` thresholds at the explicit level `t`.

A pixel **strictly above** the threshold becomes `1`, so a pixel exactly at it
becomes `0` — which matters, because "above" and "at or above" differ on exactly
the pixels a threshold was chosen to sit between. A colour image is reduced to
luminance first. The result is typed `"Bit"` rather than `"Real"` because it is
binary by construction: `ImageData` then scales nothing and the image still
reports itself as binary. With the default (Otsu) threshold a single-value image
declines, since no threshold splits one cluster.
