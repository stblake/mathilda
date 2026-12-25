# MedianFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MedianFilter[image, r]`**

replaces each pixel with the median over a (2r+1) x (2r+1) neighbourhood. Unlike a Gaussian it removes an isolated outlier EXACTLY rather than attenuating and smearing it, which is what makes it the filter for salt-and-pepper noise. It is also the one filter here that is NOT separable: a sum, a maximum and a minimum all decompose because they ignore grouping, but a median depends on a value's rank within the whole window, and grouping destroys rank -- the median of row medians of {{1,2,9},{3,4,5},{6,7,8}} is 4 where the true median is 5. For an even window the lower middle is taken rather than the average of the two, so the output is always one of the inputs.

## Examples (49)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (5)

```mathematica
In[1]:= ImageData[MedianFilter[Image[{{0.25, 0.25, 0.25}, {0.25, 1., 0.25}, {0.25, 0.25, 0.25}}], 1]]
Out[1]= {{0.25, 0.25, 0.25}, {0.25, 0.25, 0.25}, {0.25, 0.25, 0.25}}

In[2]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[3]:= MedianFilter[chk, 2]
Out[3]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAyUlEQVR42u3bsQ3AIBAEwXuL/lt+1/ABwlizBZCMIDoqSWdj3bPjq+rq86c90dEAAAAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAE4J+t3buX23c+0/PdAE+QAAAQAAACAEAAAAjAh6v4I+aPmCdIAAAIAAABACAAAAQgdkGxC7IL8gQJAAABACAAAAQAgADELih2QW6AJ0gAAAgAAAEAIAAABCB2QbELcgM8QQIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACMD5XsaoObjYDt7uAAAAAElFTkSuQmCC)

```mathematica
In[4]:= ImageDimensions[MedianFilter[chk, 2]]
Out[4]= {16, 16}

In[5]:= ImageType[MedianFilter[chk, 1]]
Out[5]= "Real"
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
In[16]:= MedianFilter[disk, 1]
Out[16]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA1ElEQVR42u3cgQmEQAxFwR+x/5bXKkI2Mq8CccgSuPUqyYnGerwCAAAEAIAAABAAAAIAQAAACAAAAQCg3t7bHuic3h/oqsoECAAAAQCgpKbuBXVvO1u2IxPgCAIgAAD01y3otm3ntu3IBDiCAAgAAG3fgrZvO1PbkQlwBAEQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEBxO9rtaAEAIAAA5Et5X8oLAAABAKCFW5B/TTQBAAQAAADZgkyAAAAQAAACAEAAAAgAAAEAIAAABACA2voAOg4ds7A2ZPcAAAAASUVORK5CYII=)

```mathematica
In[17]:= MedianFilter[ramp, 2]
Out[17]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAApUlEQVR42u3RsREAIAACMXQD9h9WF7DUs8mXlGQkWTnUNvb3+4y+BgAAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAABwAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAHSnDc/nBLwpGNv4AAAAAElFTkSuQmCC)

```mathematica
In[18]:= MedianFilter[zone, 2]
Out[18]= -Image-
```

![32x32 result](data:image/png;base64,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)

```mathematica
In[19]:= MedianFilter[noise, 3]
Out[19]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAADQElEQVR42u2dPW8qMRBFN/AkEA2CDir4t/xB6BBU0IFoEBTwXvGk1Y3kyc7sOqDEZ6oVMfay4R7sO/74WK1Wf6tA9Pv95Ou73a6+Hg6HyTKz2ay+7vV6yTL7/b6+HgwGjfVY97PdbhvbWi6XjWW0HqutxWLRWEZDn0+vIt4a/APeHH+ib7her/X1aDRKyspCh6cefa+FMqueT98sQYpVz+12q6/v93sjcq3Ppe/VOq2YTqcoAAQRXyPIkqQVHux45OnBjufectWT63OhABBEZOkFeXognoFbtB5roBRFwStR6SmPAkBQ4QiyvBcdHEUlZuEi2uuw8GUhQuu3UKN1KvqsezbRIeW1Hg9yL5cLCgBBxH8Ejcfj5B+ez2fIV4lK8rsREUWT1mMhTl+32vX0srQMCgBBDMSyDHw8krR6QbkQEQ2rLcVvrkGZltEeJgoAQYUj6HA4VKlMjSeLFJXk4/HIYgV7ENHFjvb0+qLP5Hw+J8ujABBUOILm83nICu4iSU+COxciPAn3Lr5T1AezJjCgABBUOIImk0moZ5JLkiVY0ygABBGNCNIBQtQXwppu1y4ZMRBE1AjSxQ6ewUuubFEJ1rSi0prkgAJAUOEIOh6PoblAubJFJVvT2hYKAEGFIyjai8CazmtNowAQVDiCdLW4R6pY034fzCrPMlUQRNQIWq/XjYljrOnuPpiW0blYKAAEFY4g/UWugmvBsKa7L61FASCocARZKPD4M1jT/udj7YmEAkAQGbHWq+Oxpv2hc4FQAAgikvOCqg4bt2JN+wM7GgQRoS3L3rXHzk+3pq04nU4oAAQRfgSpV4M1XbXywczBI99BEERGLPXr/K49dn6rNc1+QSCISCLIg51XLmQozZpGASCocAR1OSkDa7q7NY0CQFDhCNJj+DRBX2FNf5vvREYMBBE1gjabTWhe0Cu3f/+t1rSePIsCQBC7JmY/vhBr+uv4dJA030EQVDaCot4F1nReaxoFgCD2C8qCnWiPItfJp6883DnXybBkxEAQ0boX5NnQ1fKUFCmeLJVVj95zrvvxoLJLPSgABBGtZ0frQMaaR+QZNGkZa9v86Mmtue7H6r1oWx7rGwWAICIS/wCy3J6y/43FfAAAAABJRU5ErkJggg==)

```mathematica
In[20]:= MedianFilter[rgb, 1]
Out[20]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAxklEQVR42u3YMQ6AIBBFwZXYs0fm5ngBqGXDvNLKOPnJxidzzFiVESWe9yLvuXneQr8GAAAAAbi3N30DCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAEoNQV1H0DCwAgAAAEwL8gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAKf3AcWFBFtx1NgfAAAAAElFTkSuQmCC)

```mathematica
In[21]:= MedianFilter[sky, 2]
Out[21]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAApUlEQVR42u3a0Q2AIAwAUTHI5o7mr9NgAl84RhP6bgQul6ZAeZ97HQjjdAQEEIA4ap/NKSiAABCQdAZ843IKCiAABGSdAfYABRAAAhLPAHuAAggAAfYAKIAAEGAGQAEEgAB3QVAAASBg+7+hwx6gAAJAgD0ACiAABHgPgAIIAAH2ACiAABBgD4ACCAABZgAUQAAI2O9fkLsgBRAAAuwBUAABICAZP0cCIPXFrp/WAAAAAElFTkSuQmCC)

```mathematica
In[22]:= MedianFilter[bit, 1]
Out[22]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3bOwrEMBBEwR6j+195fAUrGP+oFxuzUEiB6a3u7gxWVVvP7/6ct71/tyN6NAAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAH4Z5VkdBf09Z3P8GzKCXAFARAAAAIAQAAACAAA3dma/tbhP2JOgCtIAAAIAAABACAAAAQgdkF2QU6AK0gAAAAQAAACAEAAACh2QXZBcgUBEAAAAgBAAAAIAADFLih2QQIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAXeoErrQ6tHvH4MUAAAAASUVORK5CYII=)

```mathematica
In[23]:= MedianFilter[byte, 2]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABU0lEQVR42u3dzQ2CQBBAYSACFyiCDqiBG/13AwdsYOcwBn+Q7x03aIjPHV8kYj1N01EVqOu6tFz1fW/9hfWIpsJXIYAAAkDAfXmonXPX27ZNHW8HGEEEgAAC8K0KGscx9anddZ3aOfH1sQOMIAJAAAFQQSoIRhABIIAAqCAVBCOIABBAAFSQCoIRRAAIIAAqSAXBCCIABBAAFaSCYAQRAAIIgApSQTCCCAABBEAFfaZqmqZJHR/dl8kOMIIIAAEEQAX9ZtVE9RLdHdEOMIJAAAEgQAX9R9Xs+15c37atuL6uqx1gBIEAAkCACrph1US4ImYEgQACQMDdKujqVRM9f3Q+0fnbAUYQCCAABFy9gtL/FpqsnYjjOIrry7K89x2aPH+/ETOCQAABIOAqFTQMQ+oB2Stc2VqIvsOZ5zl1fPa3WtHxUfVla8cVMSMIBBAAAn6MJ4+eNTdmFe2lAAAAAElFTkSuQmCC)

```mathematica
In[24]:= MedianFilter[vol, 1]
Out[24]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[25]:= ImageChannels[MedianFilter[rgb, 2]]
Out[25]= 3

In[26]:= ImageDimensions[MedianFilter[vol, 1]]
Out[26]= {12, 10, 8}
```

```mathematica
In[27]:= MedianFilter[chk, 4]
Out[27]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAv0lEQVR42u3c0QmAMAxF0Rdx/5XjDC0Egpw7QBEOyVdrJeksqvvsc6pq9PzpnggAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAF33bnszNf3m6/R8E2AFCQAAAQAgAAAEAIAA/KiK/wWZACtIAAAIAAABACAAAAQg7gXFvSATYAUJAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwO4+MJ8au66hu1gAAAAASUVORK5CYII=)

### Applications (6)

```mathematica
In[28]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[29]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[30]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[31]:= Binarize[MedianFilter[noise, 2]]
Out[31]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABmUlEQVR42u3dwY7DIAyEYbPa939l9tpDK9hAGgzfHKvKUmXNXzJ2klJrrdFQKaX1legoo84b/QQ9Kg14WL/Zf8CrtXtQwAGkAakR1GP5188//fuP1OmpmeXUxAEQdLZKRNRdLogyXqxxAAQ5BW2DnYwnNw6AIAhq2uoOS95RhwNIAzSANEAD6JyJWJahPAdAEE2fiK1sbRMxgqDUCBJNz82vOACC6C2C/osI0fRc9HEABDkFbT91WkH2giCIpuwFhWj6Uh17QRBEl/eCRNP31eEACDocQbvevb5aNM0BEERThvKiaQ6AINIADSANsB0dounhaJoDIMheUNM+GfOiLNE0B0CQU9D2D1ZdIZq2FwRBdHkvaIVIeddomgM0QANIAzSAxNGxdTTNARBE0/eCRNPjdTgAgiDoqHd+PRVNcwAE0ZQbNETT46cspyAIouZELONrASNh7sQBEARBsPOFi0F7QRBE058XJJoer8MBEOQGjS1Rs1o0zQEQRFMmYtmR9QkpPW8+veOijAMgCIKOyoJW+40coAFn6w/5to7/bNzCYAAAAABJRU5ErkJggg==)

```mathematica
In[32]:= EdgeDetect[MedianFilter[zone, 2]]
Out[32]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAB1ElEQVR42u3dwW7EIAxFUaea//9luqomG6TQBAzhvGWVkmSsd4VtAkdElGhQKd/Lj+OIXdX6O9Su/wlKlQAk69Nqtyybt2okHq/g6Pz38/UcAEEQlGLtK3i5c6/e49eQ0vq/HABBe+s4J2I9bNsbBTOgqTbmlXE4AII2R1Cp+KfHDGTm2tFTz9w6DgdAkFlQmTXZmQ1Hre91BUccAEEQVEZ1hWKzLtgVHHEABIVy9KguVbyoI9aKI4kYBNG/Z0G9azs9xl/lmTkAgiCojEq4smpHIxcAQBAE0SOJWO+Ea2TtqHavHu/YiiMOgCAISl8iGIuXmu8sU+QACIKg9NlIWhZ6Ax0cAEHUdXV0Vm1k9RlR6zgcAEECQAIgACQAAkACIAAkAAJAAiAAJACx99LE3UrTWe/LARAUmvKr2XyGb9A4AIIoZePWkcv2VlmzdOe9OACCICgFHSO3NRuJPt+IQRD5Ut6X8iQAb92ybJXZy8jnuXMvDoAgidi0tZ2ZO2h2TYQgmqojtuKW9b1rR/aOhiBygoYTNAiCnCPmHDEOgCCaqiO2+mmqOmIQRDpiOmIEQW+qBY1MQGLx0rSOGATRE/rUmuytZ2Otskf0DIsEdMQgiP70C7N0Ic4aBnH3AAAAAElFTkSuQmCC)

```mathematica
In[33]:= ImageDimensions[MedianFilter[Import[Export["/tmp/mathilda_ex.png", rgb]], 2]]
Out[33]= {16, 16}
```

### Properties & Relations (10)

```mathematica
In[34]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[35]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[36]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[37]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[38]:= ImageDimensions[MedianFilter[chk, 3]] === ImageDimensions[chk]
Out[38]= True

In[39]:= ImageChannels[MedianFilter[rgb, 2]] === ImageChannels[rgb]
Out[39]= True

In[40]:= ImageData[MedianFilter[ramp, 0]] === ImageData[ramp]
Out[40]= True

In[41]:= Max[Flatten[ImageData[MedianFilter[chk, 2]]]] <= 1.0
Out[41]= True

In[42]:= Min[Flatten[ImageData[MedianFilter[chk, 2]]]] >= 0.0
Out[42]= True

In[43]:= ImageDimensions[MedianFilter[vol, 2]] === ImageDimensions[vol]
Out[43]= True
```

### Neat Examples (3)

```mathematica
In[44]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[45]:= MedianFilter[zone, 4]
Out[45]= -Image-
```

![32x32 result](data:image/png;base64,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)

```mathematica
In[46]:= MedianFilter[zone, 1]
Out[46]= -Image-
```

![32x32 result](data:image/png;base64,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)

### Applications (3)

A lone bright pixel vanishes exactly

```mathematica
In[47]:= ImageData[MedianFilter[Image[{{0., 0., 0.}, {0., 1., 0.}, {0., 0., 0.}}], 1]]
Out[47]= {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}
```

An outlier-rejecting smooth

```mathematica
In[48]:= MedianFilter[Image[{{0.2, 0.9, 0.3}, {0.8, 1., 0.1}, {0.4, 0.7, 0.6}}], 1]
Out[48]= -Image-
```

![3x3 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAEgAAABICAYAAABV7bNHAAAAhklEQVR42u3TUQ3AQAgFQdpUHqbwhw9kXFXw0WbWAMnkcXX3icWqKr7cHQIECBAgQIAAARIgQIAAAQIECJAAAQIECBCgH/TMzOqBzLQgLwZIgAABAgQIECBAAgQIECBAgAABEiBAgAABAgQIECABAgQIECBAgAAJECBAgAABAgRIgAAB2u8F3bUJEVwIGIwAAAAASUVORK5CYII=)

Same size as the input

```mathematica
In[49]:= ImageDimensions[MedianFilter[Image[{{0., 0.}, {0., 0.}}], 1]]
Out[49]= {2, 2}
```

## Implementation notes

**Algorithm.** `builtin_medianfilter` replaces each pixel with the median over a `(2r+1)`
square (cube for a volume). Per pixel it gathers the `(2r+1)²` neighbourhood with replicate
("Fixed") boundary clamping into a scratch window and selects the lower-middle order statistic
with `window_median`, a **quickselect** (median-of-three pivot, so a nearly-sorted window — the
common case in a smooth image — does not hit the quadratic case). For an even window the lower
middle is taken, never the average of two, because a rank filter's output must be one of its
inputs.

The median is the **one operator here that is not separable**, and that is the point: a sum, a
max and a min all decompose because they ignore grouping, but the median depends on a value's
*rank* within the whole window, and grouping destroys rank — the median of the row-medians of
`{{1,2,9},{3,4,5},{6,7,8}}` is 4 where the true median is 5. So the window really is gathered.
Its value is that it removes an isolated outlier *exactly* (a single bright pixel in a constant
field vanishes), where a Gaussian only attenuates and smears it — the filter for
salt-and-pepper noise.

**Data structures.** A decoded unit buffer plus a `(2r+1)²` scratch window; the result through
`image_build_real` as a packed `"Real"` image (every image head returns a packed buffer —
`make check-image-packing`).

**Complexity / limits.** `O(pixels · k² )` to gather plus `O(k²)` average per quickselect;
radius ≤ 64 planar, ≤ 16 volumetric (the cube `(2r+1)³` grows fast).

**Attributes:** `Protected`.

## References

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)
- Tests: [`tests/test_signal_filter.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_filter.c)

## Notes & additional examples

### Notes

`MedianFilter[image, r]` replaces each pixel with the median over a `(2r+1) × (2r+1)`
neighbourhood. Unlike a Gaussian it removes an isolated outlier **exactly** rather than
attenuating and smearing it, which is what makes it the filter for salt-and-pepper noise.

It is the one filter here that is **not** separable: a sum, a max and a min all decompose
because they ignore grouping, but a median depends on a value's rank within the whole window —
the median of the row-medians of `{{1,2,9},{3,4,5},{6,7,8}}` is 4 where the true median is 5.
For an even window the lower middle is taken rather than the average of the two, so the output
is always one of the inputs.
