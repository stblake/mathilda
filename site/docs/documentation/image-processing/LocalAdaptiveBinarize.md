# LocalAdaptiveBinarize

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LocalAdaptiveBinarize[image, r]`**

binarizes by comparing each pixel to the MEAN of its own (2r+1)x(2r+1) neighbourhood, and LocalAdaptiveBinarize\[image, r, {c1, c2, c3}\] to c1\*mean + c2\*stddev + c3. A global threshold cannot binarize unevenly lit content, and that is not a tuning problem: if one half of a page is darker than the other, no single number separates ink from paper in both halves at once. Mean alone (the default {1, 0, 0}) is Bradley's method; a negative c2 is Sauvola's, tightening the threshold where the neighbourhood is busy. Summed-area tables make the window statistics O(1) per pixel regardless of r -- without them a radius-16 window would be 1089 taps per pixel. The result is typed "Bit", since it is binary by construction. Colour is reduced to luminance first.

## Examples (45)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (5)

```mathematica
In[1]:= ImageData[LocalAdaptiveBinarize[Image[{{0.2, 0.3, 0.9}, {0.2, 0.8, 0.9}, {0.1, 0.2, 0.3}}], 1]]
Out[1]= {{0.0, 0.0, 1.0}, {0.0, 1.0, 1.0}, {0.0, 0.0, 0.0}}

In[2]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[3]:= LocalAdaptiveBinarize[chk, 2]
Out[3]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3aMQ6EMBAEwV7E/79sXkDgxARUxyeS0m1gzVSrjdba+nkzk++/d6VPAwAAgAAAEAAAAgBAAP7V7W3n2+/7BzhBAAQAgAAAEAAAAgBAB5vsgrILcoIEAIAAABAAAAIAQACyC8rbjl2QEyQAAAQAgAAAEAAAApBdkLcduyAnSAAACAAAAQAgAAAEILugvB3ZBTlBAgBAAAAIAAABACAA2QX5vn+AEyQAAAQAgAAAEAAAApBdUHZBcoIACAAAAQAgAAAEAIAO9QC292S1XLLeOgAAAABJRU5ErkJggg==)

```mathematica
In[4]:= ImageDimensions[LocalAdaptiveBinarize[chk, 2]]
Out[4]= {16, 16}

In[5]:= ImageType[LocalAdaptiveBinarize[chk, 1]]
Out[5]= "Bit"
```

### Scope (22)

```mathematica
In[6]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[7]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[8]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[9]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[10]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[11]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[12]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];

In[13]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[14]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[15]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];
```

```mathematica
In[16]:= LocalAdaptiveBinarize[disk, 1]
Out[16]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABBElEQVR42u3c223DMBBFwbuG+m+ZqsAfBPiSNKeAxMhgiQUlp5K0aFs/fwIAAAQAgAAAEAAAAgBAAAAIAAABAKC5Xad9oNbmPqCrKhMgAAAEAICSmv1e0Kitpnd72fV7TYAjSAAACEDcBW3dOv79nNl3TSbAESQAAAQgH7sL6t0uereUUXdBo7ajUduaCXAEARAAAMpL74JOew/ntLsjE+AIAiAAAAQAgAAAEAAAyoefiOUh303zRMwRJAAABMAW9Kzt6LTPYwIcQQAEAIDiO2JL3o42AQIAQAAAaM1dkP+aaAIcQQIAQABsQTIBAAQAgAAAEAAAAgAAgAAAEAAAAgBAy7sBbVY3vhP7U5kAAAAASUVORK5CYII=)

```mathematica
In[17]:= LocalAdaptiveBinarize[ramp, 2]
Out[17]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABA0lEQVR42u3cQQ6DIBRF0UfT/W+ZbqAMSKl89NyxMSYnEKJgS9JzQL1/f8zW2pb7zN5/1CvaGgAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgADcs3f+vG9n1Ggfzuy+ndnrq+0jMgJMQQAEAIBOWQWtWu2sqtqqxggwBQkAAAEAIAAABACAAOQBX8RyyMl6I0AAAAgAAAEAIAAAAAhAvAvK1ftzsmkfUbXnMQJMQQAEAIDu+kWs2r+ajQABACAAALR3X1C1s1pGgClIAAAIAAABACAAAAQg3gXl13c1s387XPU8zogJAAABAKBnnpQ/ZXVkBAAAIAAABACAAAAQAAC6sA8HYTHYxd8QlgAAAABJRU5ErkJggg==)

```mathematica
In[18]:= LocalAdaptiveBinarize[zone, 2]
Out[18]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABoElEQVR42u3dUY7DIAyEYWe1978yfc1Dq02zEGz45gAVYTS/DAVztNZavNFxHNFDH34+tXp9+5V5+AmaKgbMTtsZQd9GryJeMmDqPG8SAEGbIygi2mzUjKg6qnyLBEAQBLWRUX0SL9kwdeXbJQCC9tZv9apm9PhHV00SAEGqoNYjbtWxM7o6+jQ/EgBBEHQbQTtgZzSOJACCLMRSYWfEwmfEmHst1iQAgvwp3zKdk1n1/I8qCILose3oKueIzuOZtaiUAAiCoK2wkwFHjiZCEP2JoJ23mp/cI5IACIKgbSufDBWRBEAQA4gBDCAGMIAYwABiAAOIAQwgBjCAGMAAYgADiAHhT/lI2uyierMRCYAgCIqslxdigxv0EgBBELRM+68qlY9rqhBEU66pZsNRhupOAhgQWpbdbTSxc7+g/4xZFQRBdLsKGr1HVGXfqRcqJQCCIKh0vx29owmCPOKzcKOP0fMgARCkClqyG2GVZiMSAEGqIK+pek0Vgigzgrwp7015CKIHXtDoFSvYuT4/EgBBENRWOf9T8byQBEDQ3noBqlavtZX9o4IAAAAASUVORK5CYII=)

```mathematica
In[19]:= LocalAdaptiveBinarize[noise, 3]
Out[19]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABMklEQVR42u3csaoCQRBE0Wrx/3+5TUTWYDWRmcU+N3rJaxDpy9RQYyXpPOl+/flGVeUbZ/9rzuc5t2ArvoDN3I+rQRHr59gACppNHU9BFLF+jg2gIKegUYq42mexARTkFNROMvvm2AAKGn4Kooi9c2wABQliFCGIURAEMUEMFCSIuZrWC6Ig6AVFLwgUpBdEEdELoiDoBcUDDVDQhLsgihDEKAiC2M/n6AWBgvSCzLEBFAS9oOgFwRegF2SODaAgCGKCGHwBglhGX03bAAoSxOKHW6MXREHwQCN6QaAgQYwiVoZBG0BBTkEUIYhREDzQmHk1bQMoSBBrJxm9IAqCXlD0gkBBrqMpQhCjIHigIYiBggQxV9N6QRQEvaD44VZQkAcaVBO9IAqCBxrxQAMU9Dc8AHMcLsJ4z2aEAAAAAElFTkSuQmCC)

```mathematica
In[20]:= LocalAdaptiveBinarize[rgb, 1]
Out[20]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABPElEQVR42u3dMQ4DIQwFURPl/lcmRdrdAglkA2/qFMmO7P3CQFpE9MByen9+zB+PJhcCCCAABNzLd9bbvLV2ZEp5+11vn1cBWhAIIAAEnJqCstLIKKOpLCvFqQAtiAAQQAB2SUGz0sJo2lm9JrM6fZmIaUEggAAQcOpELDaffKkALQgEEAACpKDcfTLVsC9ICwIBBIAAa0Fnp52syaAK0IIIAAEEoFoKWr0GUm1NafT7SEFaEAggAAQQAAIIAAEEgIC4+KT87vcFRdJkUAVoQQSAAALgvqC9zoKNpj4n5bUgEEAACNj9jNhtd02v3i+kArQgAkAAAbAWlLtrOmtXtgrQgggAAQTgtjNio2spsyZQTsqDAAJAAAH4v8xX/6d8tYlYtdsgVYAWRAAIIADVUpDbEVUAASCAABBwND+H/ma+aKm/MAAAAABJRU5ErkJggg==)

```mathematica
In[21]:= LocalAdaptiveBinarize[sky, 2]
Out[21]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAAoUlEQVR42u3b0Q2DMAxF0WeU/Vd2/hkglpJzN6BHNi001d0djfX5CAAAEAAAAgBA56skfgeYAAACAEAAAAgAAAEAIAAABACAAAAQAAACcGfrtQv+/xW2qkyAFSQA7gGPNn08wgRYQQB08z3AETQTAEAA4nyA7/0mwAoSAM+Chnf69PN/E2AFCQAAAQAgAAAEAAAAxfsAEyAAAAQAgAAA0Lk22q4WdcM2z2MAAAAASUVORK5CYII=)

```mathematica
In[22]:= LocalAdaptiveBinarize[bit, 1]
Out[22]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3asQ2AMAwAwTdi/5XNDGmg4L5GaU64sDy7ux00Myefd/j8796/0qcBAABAAAAIAAABACAA/2qqtdv57n1/gBEEQAAACAAAAQAgAAD0YrfdTu6CjCABACAAAAQAgAAAEIDcBWW3k7sgI0gAAAgAAAEAIAAABCB3QdntuAsyggQAgAAAEAAAAgBAAHIXZHfkLsgIEgAAAgBAAAAIAAAByF2Q9/0BRpAAABAAAAIAQAAACEDugnIXJCMIgAAAEAAAAgBAAADopR6fA2WxoEgxUAAAAABJRU5ErkJggg==)

```mathematica
In[23]:= LocalAdaptiveBinarize[byte, 2]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA+ElEQVR42u3dgQ2EQAgAQTD23zI2od5xzJbwEwjRmM+IqNCyLj8BAAACAEBruv0E/1RVJsAKEgAAAuAKGnjtmAArSAAACIAraO01kpkmQAAACAAAAQAAQAAACEB4FnRWuz3zMQEABACAAJx6Bb31BqrLmywTAEAAAAiAKyhGPsMxAQAEAIAAuIJmXi8mAIAAABAAV1D48t0EWEECAEAAXEHbf/n+9VVjAqwgAQAgAK6gM57VxMdvBk2AFQRAAADIFXTGVWMCrCABACAArqCZV40JsIIEAIAAdL+Cdrteulw1/kfMChIAAALQ5QryrMY3YlaQAAAQgJE9krIu0uOBulYAAAAASUVORK5CYII=)

```mathematica
In[24]:= LocalAdaptiveBinarize[vol, 1]
Out[24]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[25]:= ImageChannels[LocalAdaptiveBinarize[rgb, 2]]
Out[25]= 1

In[26]:= ImageDimensions[LocalAdaptiveBinarize[vol, 1]]
Out[26]= {12, 10, 8}
```

```mathematica
In[27]:= LocalAdaptiveBinarize[chk, 4]
Out[27]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3aMQ6EMBAEwV7E/79sXkDgxARUxyeS0m1gzVSrjdba+nkzk++/d6VPAwAAgAAAEAAAAgBAAP7V7W3n2+/7BzhBAAQAgAAAEAAAAgBAB5vsgrILcoIEAIAAABAAAAIAQACyC8rbjl2QEyQAAAQAgAAAEAAAApBdkLcduyAnSAAACAAAAQAgAAAEILugvB3ZBTlBAgBAAAAIAAABACAA2QX5vn+AEyQAAAQAgAAAEAAAApBdUHZBcoIACAAAAQAgAAAEAIAO9QC292S1XLLeOgAAAABJRU5ErkJggg==)

### Applications (6)

```mathematica
In[28]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[29]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[30]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[31]:= Binarize[LocalAdaptiveBinarize[noise, 2]]
Out[31]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABcklEQVR42u3dOQ7CQBBE0RrE/a88JAhBwCIMs76KSNwyQvU11XTbJUnNVbXePj6olJJ3enatOq/rnEJd5QforPO9NSCifR0OgKC9Ve5PQasi4pNre30vDoAgp6CtTiMt70EQgyD6+hQ0Ml5GQ82ROhwAQZufgvRn+tbhAAgSxCCiYx0OgCBBrEKEIAZBNHA7eufW9L/rcAAE6QUNZcls1prmAAgSxKrQFHNBEETmgmJBgyBIENsHEb/qgx2pwwEQJIjVGRYZVp2a5gAIEsSWmXaesTXNARDkFGQuKOaCIIgsaMSCBkGQIKY13bQPxgEQJIhV/1716ztxAAQ5BXkQR8wFQRCZC4oHtxIECWIQYUEDgsiCRjZpTXMABAli0z3+veX9mAuCIBpqQUNrOuaCIIjMBcWDWwmCzAVBjSAGQWRBI/P2nTgAggSxqd9MOntrmgMgSBCrq7yZ1FwQQdCSQUyfJ+aCIIj+H8QgIhY0IIia6gJCpSLODfkqtAAAAABJRU5ErkJggg==)

```mathematica
In[32]:= EdgeDetect[LocalAdaptiveBinarize[zone, 2]]
Out[32]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAB4ElEQVR42u3dwXKEIBBFUUzl/3+ZbJIUi1hKQLvR81az0WHsencaaJutlFLLt2r9/Vi2bSs9aq9t1XufDLrit+w9249CoRKAYG218cYZi+3Z82rsrP69e/fhAAh6OYLaLCgqKzg10El4vHP8Z+7PARAEQXU2dqIylgyZVe9klgMgCILqldh521pQ77UcAEEQ9O/l6CdhJwpHHABBlqNrj8XegJ2rcQRBEEQ/+syAnd5l5CHmDoy5vbYd80gxAwdAkIlYnb3E+rYN/TPPx6Y8BNFhFrRKmd+szGdWJjOSQXEABMmC6l2ZT+b1oqjfywEQJAsKmfiURZadr8YmB0AQBKVd/r01HdyZKHEABJEACAAJwBuyoFXWbVbMplRHQxAJgACQAAgACYAA0GF1tElZsSkPQSQAAkACYFN+kRqbFWuZOACCIKg8pcZmxVomDoAgCJqyubxiRjQLjyN9ljgAgiAopE7mztdXMzSS9aY8BNGfCBr5B++1be8b65knWSPj1LIMgkjXRF0TSQD0jtY7mgMgCIKcoOEEDQiiJ7Usc46Y6mgIojJvR6z3nz3q5NNsp6lyAATRlPb1GSZcmTfWnSkPQXTbjlhU1pGtTNFyNARR+I7YKidoRI1NyzIIoiN9AdB5QsJTEVERAAAAAElFTkSuQmCC)

```mathematica
In[33]:= ImageDimensions[LocalAdaptiveBinarize[Import[Export["/tmp/mathilda_ex.png", rgb]], 2]]
Out[33]= {16, 16}
```

### Properties & Relations (6)

```mathematica
In[34]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[35]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[36]:= ImageDimensions[LocalAdaptiveBinarize[chk, 3]] === ImageDimensions[chk]
Out[36]= True

In[37]:= Max[Flatten[ImageData[LocalAdaptiveBinarize[chk, 2]]]] <= 1.0
Out[37]= True

In[38]:= Min[Flatten[ImageData[LocalAdaptiveBinarize[chk, 2]]]] >= 0.0
Out[38]= True

In[39]:= ImageDimensions[LocalAdaptiveBinarize[vol, 2]] === ImageDimensions[vol]
Out[39]= True
```

### Neat Examples (3)

```mathematica
In[40]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[41]:= LocalAdaptiveBinarize[zone, 4]
Out[41]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABh0lEQVR42u3dwW7EIAyEYafq+7+ye+khl5W2zRoMfPMAEWE0vxwC5srMjF9d1xX/1e0x26pifr6CpooBs1MVEQk783AkARAEQTkbNU/i3A2bf30XCYAgCMpRUR2Jmg5oeud9JQCCztb36lVN9ZirqyYJgCBVUH4ibitiZ2Sl9Gp+JACCDkdQPsjVCdipxpEEQJAPsS2XjqvHeX/+k3FKAARB0JZLwa+e2a1ykwAG+BDLURVF531Es95RAiCIAcQABlC3KuiEyqdDRSQBEMQAYgADKDZajl797Nh9/NXL1xIAQQwgBjCAGMAAYgADiAEMIAYwgBgQlqNj8uGFWPynvARAEDGAAcQABzQc0JAACCIGMIAYsHq/oIp1kpHVUYfx6xcEQRSdmnVUNE1dpZ2aBDAAgtoeXjih3b0EQJDe0XpH6x0NQbTTJT474ah6HiQAgnyIHds0tcOGAQmAIFWQ21TdpgpB5E55d8oTBB2+L+hTsYKd9+dHAiAIgnLHLYirbFmUAAg6Wz8DPqycYJELmAAAAABJRU5ErkJggg==)

```mathematica
In[42]:= LocalAdaptiveBinarize[zone, 1]
Out[42]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABlElEQVR42u3dQQ7DIAxEUafq/a9Mt1k0Ummh2OHNBaIwmi8Tgn201lq80XEcMVoXj0qhVe/7CFoqBqxO3hlBn8QwM0aq4Ou8hhIAQZunJyLaCuzMqDoyVGW9GJcACIKgNjOeGVCzCk2fvLsEQBAENdhZhyMJgKC99bzTxmr2d54ZGzcJgCBV0NdV0F2xM7s6Oq+bBECQKqjE4XW2am1UdSQBEARBt8fO1XMz4EgCIGhzBP0TBdn+KZqBIwmAIBpSBY2KZJVfGUfhqLcikgAIgqCtLmJkq44kAIIgiBYiTgIgiAHEAAYQAxhADGAAMYABxAAGEAMYQAxgADGAAcSAcChPMeWemgRAEASVa3BRsY+0BEAQdSFo1YWF6thxTRWCqAtB/0RENhxl6HckAQxQBZVrcFFxWI8EQBAN+RY0G0exWU9pCYAgCCrdb6dis1YJgCAafiJ2VxzN3iRKAASF9vXmiJkjBkFkmqppqgRBZsqbKW+mPARR1BviswOafqncrtZHAiBIFdQybZqqb/r8HQ1B1KMXyGy4u/PLgMIAAAAASUVORK5CYII=)

### Applications (3)

The result is binary, typed Bit

```mathematica
In[43]:= ImageType[LocalAdaptiveBinarize[Image[{{0., 0., 1.}, {0., 1., 1.}, {1., 1., 1.}}], 1]]
Out[43]= "Bit"
```

Each pixel vs its local mean

```mathematica
In[44]:= ImageData[LocalAdaptiveBinarize[Image[{{0., 0., 1.}, {0., 1., 1.}, {1., 1., 1.}}], 1]]
Out[44]= {{0.0, 0.0, 1.0}, {0.0, 1.0, 1.0}, {1.0, 1.0, 0.0}}
```

A negative c2 is Sauvola's rule

```mathematica
In[45]:= ImageData[LocalAdaptiveBinarize[Image[{{0.2, 0.9}, {0.3, 0.8}}], 1, {1, -0.2, 0.}]]
Out[45]= {{0.0, 1.0}, {0.0, 1.0}}
```

## Implementation notes

**Algorithm.** `builtin_localadaptivebinarize` thresholds each pixel against a statistic of its
own `(2r+1) × (2r+1)` neighbourhood rather than a global level — the only way to binarize
unevenly lit content, since if one half of a page is darker than the other, no single number
separates ink from paper in both halves. The rule is `g > c1·mean + c2·stddev + c3`, with the
coefficients defaulting to `{1, 0, 0}` (Bradley's mean thresholding);
`LocalAdaptiveBinarize[image, r, {c1, c2, c3}]` sets them, and a negative `c2` gives Sauvola's
method, tightening the threshold where the neighbourhood is busy.

The window statistics are `O(1)` per pixel via **summed-area tables**: a padded prefix-sum
table `s1` for the mean, and a second table `s2` of squares (built only when `c2 ≠ 0`, since
the default never needs the standard deviation) for the variance `s2/area − mean²`, clamped at
0 before `sqrt` because cancellation can push a uniform window a hair negative. Without the
tables a radius-16 window would be 1089 taps per pixel.

**Data structures.** A grey plane, one or two `(PH+1)(PW+1)` summed-area tables, and a
`width · height` byte mask; the result is built by `bit_image_from_mask` as a `"Bit"` image —
the output is binary by construction, so it is typed `"Bit"` and handed back as a packed buffer
(every image head returns one — `make check-image-packing`).

**Complexity / limits.** `O(pixels)` regardless of radius. Radius 1–256; colour is reduced to
luminance first. The coefficient triple must be numeric.

**Attributes:** `Protected`.

## References

**See also:** [List](../../lists-and-iteration/List/), [Binarize](../../image-processing/Binarize/), [ImagePad](../../image-processing/ImagePad/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`LocalAdaptiveBinarize[image, r]` binarizes by comparing each pixel to the **mean** of its own
`(2r+1) × (2r+1)` neighbourhood; `LocalAdaptiveBinarize[image, r, {c1, c2, c3}]` compares to
`c1·mean + c2·stddev + c3`. A global threshold cannot binarize unevenly lit content: if one
half of a page is darker than the other, no single number separates ink from paper in both
halves at once.

Mean alone (the default `{1, 0, 0}`) is Bradley's method; a negative `c2` is Sauvola's,
tightening the threshold where the neighbourhood is busy. Summed-area tables make the window
statistics `O(1)` per pixel regardless of `r`. The result is typed `"Bit"`, and colour is
reduced to luminance first.
