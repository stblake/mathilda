# Closing

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Closing[image, r]`**

dilates then erodes with the same element, filling dark features smaller than it. Idempotent, like Opening, and the two bracket the image: Erosion \<= Opening \<= image \<= Closing \<= Dilation pointwise everywhere. A "Bit" image stays "Bit"; other types give "Real".

## Examples (41)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (7)

```mathematica
In[1]:= ImageData[Closing[Image[{{1., 1., 1.}, {1., 0., 1.}, {1., 1., 1.}}], 1]]
Out[1]= {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}}

In[2]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[3]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];
```

```mathematica
In[4]:= Closing[disk, 1]
Out[4]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3ciw2AIBBEwT1j/y1jFSuQzKvAODlC8DNJVrStxy0AAEAAAAgAAAEAIAAABACAAAAQAADq9p52QWt1H9DNjAkQAAACAEDJtN8Lau9q6jeovGsyAZYgAAIAQAAACAAAAQCgXHgWdPuZz64zIhNgCQIgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIDiGzHfiAkAAAEAIAAABACAAABQzj0Lir8mmgBLkAAAEAC7IJkAAAIAQAAACAAAAQAAQAAACAAAAQCgv/sAoIQVtzrUII4AAAAASUVORK5CYII=)

```mathematica
In[5]:= Closing[disk, 2]
Out[5]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3ciw2AIBBEwT1j/y1jFSuQzKvAODlC8DNJVrStxy0AAEAAAAgAAAEAIAAABACAAAAQAADq9p52QWt1H9DNjAkQAAACAEDJtN8Lau9q6jeovGsyAZYgAAIAQAAACAAAAQCgXHgWdPuZz64zIhNgCQIgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIDiGzHfiAkAAAEAIAAABACAAABQzj0Lir8mmgBLkAAAEAC7IJkAAAIAQAAACAAAAQAAQAAACAAAAQCgv/sAoIQVtzrUII4AAAAASUVORK5CYII=)

```mathematica
In[6]:= ImageDimensions[Closing[disk, 2]]
Out[6]= {16, 16}
```

```mathematica
In[7]:= Closing[bit, 1]
Out[7]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAm0lEQVR42u3RAQ0AAAjDMMC/5yODhHQS1k6S0lljAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwIcWDdQEvLmeTUQAAAAASUVORK5CYII=)

### Scope (19)

```mathematica
In[8]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[9]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[10]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[11]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[12]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[13]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[14]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[15]:= volb = Image3D[Table[N[Boole[x <= 6 && y <= 5]], {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];
```

```mathematica
In[16]:= Closing[chk, 1]
Out[16]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAr0lEQVR42u3YMQoAIAhAUQ3vf2U7QggRDe/PTj5sKCOiY1D3aFyHlhUAACAAAAQAgAAAEAAAelf523EBAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABAABAAAAIAAABAKDnlRXcLTNdgCdIAAAIAAABACAAAATg1zZiggfACGO6ngAAAABJRU5ErkJggg==)

```mathematica
In[17]:= Closing[ramp, 1]
Out[17]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAApklEQVR42u3RMQ0AMAwDwaQMzB9sg6FSpC73o0dfJ7n1UBL74n5KXwMAAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAAuAAAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAADaaQDUrwS8mn3ouAAAAABJRU5ErkJggg==)

```mathematica
In[18]:= Closing[noise, 2]
Out[18]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABnElEQVR42u3dwW6CQBhF4V9pomGn7/92JGyNCwVXujMsalvsCAPznVXTxQRzem/KtZZN27b3GEFd18+v+76Pdxmec7vdkpyzxOvZBmaFAAIIAAEEgAACMAObrut+vRFbyo3Sf84fUlVVmp/u7VYCVBB+5Ot0Oo2K/1iu1+uoSP7lnFQVIQEggAACQAABIIAAzHIjtqYXs9/vI8UutNvtIsUONrweCVBBeLuCPhHJHCoiPrw7Dc95tadJgApSQbNE0jQtAQSAAAIIAAEEgIBib8SGu0qYpmPq3UkCVJAtaPZ3i0qepiVABamg2SNZ8jQtAQQQAAIIAAEEgAA3YmGajkl3JwlQQSooqw8yrGmafvVaht+XABWkgrJ6t6i0aVoCCCAABBAAAggAAW7EwjQdk+5OEqCCCq+gnP/HTgl/NS0BKshvQdl+kKGEaVoCCCAABBAAW1CseneSABUEFZTh7iQBKqhsNpfL5dtHGZ7P57cPPRwOSc45Ho9ZXU+qRzpKgArCs4Kaprkv7ampS78eCVBBIIAAEEAACCCgbB6Ab9GaPERhUQAAAABJRU5ErkJggg==)

```mathematica
In[19]:= Closing[rgb, 1]
Out[19]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAxUlEQVR42u3YMQ4AERRFUUTPEizVzlmBQoU4t5xqMicv+ZnYWh9hp3rZ8/LIey6ep6CjAQAAQAAACAAAAQAgAH+Vq29gAQAEAIAAuIJkAQAEAIAAuIJkAQAEAIAAuIJkAQAEAIAAuIJkAQAEAIAAuIJkAQAEAIAAPHsFFd/AAgAIAAAB8C9IFgBAAAAIgCtIFgBAAAAIgCtIFgBAAAAIgCtIFgBAAAAIgCtIFgBAAAAIgCtIFgBAAAAIgCtIFgBAAAAIwO1NSLEEWVqqSJEAAAAASUVORK5CYII=)

```mathematica
In[20]:= Closing[byte, 1]
Out[20]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA+0lEQVR42u3aMQqFMBQF0UQkqbKJVK/L/lennZ1FIKDomfI1Hxy8DPJzRBxpglqr+8L7lvAoBBBAAAggAAQQAAIIAAH/Ym+tJd+CfAsyQSCAABCgglSQCjJBIIAAEKCCVIoKMkEggAAQoILUiwoyQSCAABCggtxVkAkCAQSAABXkroJMEAggAASoIHcVZIJAAAEgQAW5qyATBAIIAAEqyF0FmSAQQAAIUEFfv0eEN8AEgQACQIAK+sB9jOENMEEggAAQoIJUzUXO2RtggkAAASBABT14770veRCzv3tHKSX5X5AJAgEEgAAVtK4u3sZs7aggEwQCCAABL+MEwNUVwcoNUj4AAAAASUVORK5CYII=)

```mathematica
In[21]:= Closing[vol, 1]
Out[21]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[22]:= Closing[volb, 1]
Out[22]= -Image-
```

![12x10x8 volume](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQQAAAEECAYAAADOCEoKAAADTElEQVR42u3csW2DUBSGUWylpIss78AAbMKUDOAdGICe0kpLjVJFSuEkiuLAg/+czp15WJ+ub/GqCgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAgIM4OYJtzfP89vlzXdcXp4IgBEfgEWFAEMIjIAoIggAIA4IgAsKAIAiAMCAIIiAKCIIACAOCIALCgCCIgDAgCAIgCgiCCAgDgiAAwoAgiIAwIAgCIAoIgggIA4IgAsKAIAgAwkB5QRABUWBb5xK+xDAMdzEoI8jegyAUYRzHZRzHxSsRBgRBGIQBQfg+DF6P3Q6CYFowLSAIwiAMCIIwCAOCYL9gv4AgmBZMCwiCMAgDgiAMwoAg2C9gvyAIpgVMC4IgDAiDIAgDwiAI9gvYLwiCaQHTQoCX1Af/iELTNGc/g/XdbrdXpyAIwiAACMI+wiAKIiAImBaq513S2ve9/YwgCIMpoKrEQBCEwV8BBMF+QQAQBNNCzLQgAoJAcBgEAEEID4MIIAjB+wUBQBDCpwURQBDCwyACCEJwGAQAQQjfL4gAghA8LQgAghAeBhFAEILDIAAIQvh+QQSo3KmIS18RBEAQAEEABAEQBEAQAEEABAEQBEAQAEEABAEQBABBAAQBEARAEABBAAQBEARAEABBAAQBEAQgLAht2169ChAEUQBB+DoKwgCCIAwgCMIAgmC/AIJgWgBBEAYQBGEAQbBfAEEwLYAgCAMIgjCAINgvgCCYFkAQhAEEQRgg1Sn54YdhuG/9HaZpuqSef9d1buwSBGFIDoIICIIwBAdBAARBGMKDIAKCIArBQRAAQRCG8CCIgCAIQ3AQBEAQWCEMJQdBBASBlaNQUhAEAEHYOAxbB0EEEISCwrBFEEQAQSg0DGsEQQAQhJ1E4b+CIAIIwg7D8KwgCACCcIAw/CUIIoAgHCwMvwmCACAIB4/CT0EQAQQhKAyPgiACEBqGvu8XJwEAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABwEO/6wz5ImEeYTQAAAABJRU5ErkJggg==)

```mathematica
In[23]:= Closing[disk, 3]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAxklEQVR42u3d0Q2AIBBEwV377/lswjNo5lWgTOCDQGiSyUHN7H5O25N+N1cEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAHq8Zvlc0PY5n/UBWj5HZAZYggAIAAABACAAAAQAgF6s8/XNGjNAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABAKC4I+aOmAAAEAAAAgAAgCEAAEAAYi8o3hEzAyxBAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwE+6AeNFFLTOwgnoAAAAAElFTkSuQmCC)

```mathematica
In[24]:= Closing[disk, 4]
Out[24]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAm0lEQVR42u3RAQ0AAAjDMMC/5yODhHQS1k6S0lljAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwIcWDdQEvLmeTUQAAAAASUVORK5CYII=)

```mathematica
In[25]:= ImageChannels[Closing[rgb, 1]]
Out[25]= 3

In[26]:= ImageDimensions[Closing[vol, 2]]
Out[26]= {12, 10, 8}
```

### Applications (4)

```mathematica
In[27]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[28]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[29]:= Binarize[Closing[noise, 1]]
Out[29]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABg0lEQVR42u3cwY4CIRCE4Waz7//KeNt4cCOoIzT91XnS0VSqBn4ytN57jydqrT17JAbGmPNAP0FLxYDF+q3wJ0cq4ptzJEAF0V+qIqJXWo3Mzp+dOTtHAlSQVVDqFcUVKxMJUEHEAAYQA6yCztbI5u7qORKggmqr9cn8ZD+N2u33S4AKgqN71YPyVWhaAlQQfWQjBk1LgAoiBjCAGABHBzT90hwJUEEqaNvToqvn3G/c/tvE3T8/wohG5kiACqKHJ2KVv+FahaYlQAUVXwWdipSzoGkJYAADiAEMIDg6SqJpCVBBKig1Uo7kaFoCVFDA0a4XW4emJUAFwdHHXxG2M5qWAAYwgBjAAIKjoySalgAVpIKOQcqREE1LgAoKl3Vku2PnJDQtASqo+Cpo9u0PTUuACqLNT8RIAhhAcHRkQNMSoIJU0JFIOZKgaQlQQQFHZ77+PTualgAVBEe/fKAMTUuACqIPbsSgaQlgAMHRkQ1Nv1PdEqCCVNDxSDl8oEEqaFPdAEWPENxiPMNNAAAAAElFTkSuQmCC)

```mathematica
In[30]:= EdgeDetect[Closing[disk, 1]]
Out[30]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA6ElEQVR42u3cwQ2DMAxAURux/8phAg45WLHh/QWK+uTIEmkzIlboWJevAAAAAQAgAAAEAIAAABAAAAIAQAAAqLb71Aev1etFXGaaAEeQAAAQgD+V1feCdred6m2k2/OYAEcQAAEAoOlbULftYsrzmwBHEAABAKD46BuxbtvO7nNWv7kzAY4gAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAAKAbeC3q7VzP9drQJcAQJAAABCL8R80t5E+AIEgAAAmAL8q+JJsARJAAABMAWJBMAQAAACAAAAQAgAAAEAIAAABAAAAJwvgcg2Ce7XwXFrwAAAABJRU5ErkJggg==)

### Properties & Relations (6)

```mathematica
In[31]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[32]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[33]:= ImageData[Closing[disk, 0]] === ImageData[disk]
Out[33]= True

In[34]:= ImageDimensions[Closing[disk, 3]] === ImageDimensions[disk]
Out[34]= True

In[35]:= ImageData[Closing[Closing[disk, 1], 1]] === ImageData[Closing[disk, 2]]
Out[35]= True

In[36]:= Max[Flatten[ImageData[Closing[bit, 1]]]] <= 1.0
Out[36]= True
```

### Neat Examples (2)

```mathematica
In[37]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[38]:= Closing[zone, 2]
Out[38]= -Image-
```

![32x32 result](data:image/png;base64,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)

### Applications (3)

```mathematica
In[39]:= ImageData[Closing[Image[{{1, 1, 1}, {1, 0, 1}, {1, 1, 1}}, "Bit"], 1]]
Out[39]= {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}}

In[40]:= ImageType[Closing[Image[{{1, 1, 1}, {1, 0, 1}, {1, 1, 1}}, "Bit"], 1]]
Out[40]= "Bit"

In[41]:= ImageData[Closing[Closing[Image[{{1, 1, 1}, {1, 0, 1}, {1, 1, 1}}, "Bit"], 1], 1]]
Out[41]= {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}}
```

## Implementation notes

**Algorithm.** `builtin_closing` is `morph_builtin(res, MORPH_DILATE, two_pass =
true)` — a **dilation followed by an erosion** with the *same* structuring
element. The shared `morph_builtin` runs `morph_run` once for the first pass and,
when `two_pass`, again with the opposite operation (`MORPH_DILATE` then
`MORPH_ERODE`), reusing the same support mask both times. Using the same element
both times is what makes the pair **idempotent** — `Closing[Closing[f]]` equals
`Closing[f]` — and what makes it a closing rather than merely two smoothings; a
different second element would still smooth but would not be a closing.
Geometrically it fills dark features smaller than the element while leaving larger
ones close to their original size. Each pass inherits `Dilation`'s machinery: the
separable van Herk–Gil-Werman max/min for a full rectangle, `morph_direct` for an
arbitrary element, and replicate padding. Because dilation and erosion are duals
and the padding is self-dual, the family brackets the image:
`Erosion <= Opening <= image <= Closing <= Dilation` pointwise everywhere.

**Data structures.** Two flat `double` scratch buffers `a` (first pass) and `b`
(second pass), plus the `unsigned char` support mask. A `"Bit"` image stays
`"Bit"` (`image_build_typed`), every other type gives `"Real"`.

**Complexity / limits.** Twice a single morphology pass: `O(width · height ·
channels)` amortised for a full rectangle (independent of `r`), `O(width ·
height · channels · |support|)` for an arbitrary element. A volume takes the
rank-3 two-pass path.

**Attributes:** `Protected`.

## References

**See also:** [Image3D](../../image-processing/Image3D/)

- J. Serra, *Image Analysis and Mathematical Morphology* (Academic Press, 1982).
- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`Closing[image, r]` dilates then erodes with the same element, filling dark
features smaller than it. Using the **same** structuring element for both passes
is what makes it idempotent — `Closing[Closing[f]] = Closing[f]` — and what makes
it a closing rather than two unrelated smoothings.

Like `Opening`, it is idempotent, and the two bracket the image:
`Erosion <= Opening <= image <= Closing <= Dilation` pointwise everywhere. Each
pass reuses `Dilation`/`Erosion`'s separable van Herk–Gil-Werman machinery, so
the cost does not grow with the radius. A `"Bit"` image stays `"Bit"`; other
types give `"Real"`.
