# MeanFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MeanFilter[image, r]`**

averages over a (2r+1) x (2r+1) neighbourhood. This IS a convolution with a normalised box, and it is implemented as one rather than as a separate averaging loop -- two implementations of one identity is how the identity quietly stops holding. Being a full rectangle the kernel is separable, so it costs kw + kh rather than kw \* kh.

## Examples (49)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (5)

```mathematica
In[1]:= ImageData[MeanFilter[Image[{{0., 0., 0.}, {0., 1., 0.}, {0., 0., 0.}}], 1]]
Out[1]= {{0.111111, 0.111111, 0.111111}, {0.111111, 0.111111, 0.111111}, {0.111111, 0.111111, 0.111111}}

In[2]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[3]:= MeanFilter[chk, 2]
Out[3]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABHklEQVR42u3dsQ6CMBRA0adhgpm1/BP/v8DKDKv+gG9obIKN585NSTyhJvIMj3VdX/GhUkq0aFmWqvXbtnW9f1b2eT5DtwYAAAAB+N+G7Nt5HMcmF7iuq2p97XV/bf+sfd/dAY4gAQAgAAAEAIAAABAAAAAEAIAAANAdDdncS6snQed5Vq2fpqnr/bOO43AHOIIEAIAAABAAAAIAQADubsj+M9VqOrr333Zq98+a59kd4AgSAAACAEAAAAgAAAEIc0FhLkiOIAACAEAAAAgAAAEAoDAXFOaC5AgCIAAABACAAAAQAAAKc0FhLkiOIAACAEAAAAgAAAEAIAAABACAAABQfPdO+ewd6NHoSVBUThH3sn94p7wjSAAACEAfvQGGSmMaSb89kAAAAABJRU5ErkJggg==)

```mathematica
In[4]:= ImageDimensions[MeanFilter[chk, 2]]
Out[4]= {16, 16}

In[5]:= ImageType[MeanFilter[chk, 1]]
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
In[16]:= MeanFilter[disk, 1]
Out[16]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABWklEQVR42u3d0Q2DMAxFUbfqGLAHDMKULMIesEe7QPNhKTShnPsZIaH0ytaTSeEREe9AM55+AgIIAAEEgAACQAABIIAA/I5XqxsPw/B1fRzH1PUljuP4ur7ve+p6FaAFgQACQIAUVDfVTNPUVQratq1JalIBWhABIIAAXD0FZdPOsixdpaAsUpAWBAIIAAF3S0GlNJJNO/M8R4snbtk0VaLWjEgFaEEEgAACcJUUVJrVZNd7o9a+pCAtCAQQAALuNgs6e/YSjU5rn70vFaAFEQACCAABBIAAAkAAAYiOZ0GlJz7Z9d5mRLX2pQK0IBBAAAj41xRUOhWcXe8tBdXalwrQgkAAASDgbrOg0vt2otIp5bP/Kb+ua2pfZkFaEAggAAR4X1Dd2chV3pqoArQgEEAACLg4j2j0NVVf0FABWhAIIIAA3DMFQQUQAAIIIAAEEAACCAABBODnfABPRX8jEu3DywAAAABJRU5ErkJggg==)

```mathematica
In[17]:= MeanFilter[ramp, 2]
Out[17]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAsklEQVR42u3RsQ2AAAwDwUDpIlL2HxYWCFRINPelS9+R5KqlJNtc3b3uM2N/+efpz7P0awAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAAAAFwAAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEDfdAMQ8wSe4N77HQAAAABJRU5ErkJggg==)

```mathematica
In[18]:= MeanFilter[zone, 2]
Out[18]= -Image-
```

![32x32 result](data:image/png;base64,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)

```mathematica
In[19]:= MeanFilter[noise, 3]
Out[19]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAADhElEQVR42u2dy47iMBREw1tiAfw3vwoSLADxnsXMpKslV3KdhEZNTq3ckWNu0lThW34N1uv1s/iH8/n8v1hcLpeyPBgMkuXpdFqWt9tt8vpwOExe13Zms1lZ3mw2yeuuvovNxRNpR2Pe7/e19d3zOiwWi6/6BXgr+Ae8GWOl2PP5TJYdzUejUS2F9frtdkvWcdfd52p9Vyc3Hlc/Es/9fi/Lj8ej9qWfTicYgASBvxKkfzgJctA64/G48b2RdpTykfZz42nzXLnta28TBiBBPZcglzhEekGu9xLpOWgd7UW4e3N7R7nxuF5N7rPodcVkMknKGgxAgnouQYfDIUkNLUegFIskPk7itB1Hc22nq3ic/DofKZLQOajPBgOQIBKxrESjK0q2kaxIPHqvs9a1jlrNVi4Ccbp4NOZvz853EAnqtwQpHSJWahtKKq7Xa1ZC5NrRePRz9d5IPNqO3utic5KlzxXxvmAAEkQilmUFt6FkZARKJUJjiLSjZX2WSHLkemiu/cjooXsP2NFIECiZulwuGw/K51Iy4vMUgVGqiES08Z1cTyzXd3LQyQwwAAkiEcsalG9DyT5b0+59wgAkqOcSpAmC/jpHeiNY03Ep0/esnhsMQIJ6LkHz+TxJDWerYk0XYR/MySyJGBIESgna7XZZM4G7Gi3qmzXt4ocBSBDzgrIWGnRFyT5Y05F3AgOQIBKxrHlBXY0W9cGadj0xFmggQaB2XpBSFWu6aOSDuXfFvCAkCCRHxLQX5JKyVyxk6LM1DQOQIOYFNV6ggTVd7fkwLwgJArUSpJLSZnU81nR1bCzQQIJAUoJWq1VjOxprutp3imynBgOQIBKxWi/oXXvs/HZr2r0fZkcjQSCZiEXWiL16j53ig6xpLeu9SBASBJLzgpQmWi6wphv5YC75IhFDgkDJhuPxmOUFYU0388HYuBUJAkkJimzW+pN77HySNe1AIoYEgdpELPcEDazp6ntZI4YEgU4SsZ/c/r345dZ0wTliSBDoYkTMHV6MNV2dDBZs3IoEgS42bn3XHjufZE2zQAMJArWnqUZkIXL++6tPPs09jz73XPg2J7FqkuXmBZGIIUEgeYKGUsNt3BrZ0NX94msvwnk7uefFdxVPm/PiNRlUb41zxJAgUMvm3LPRI76K+jxtei9K7YiV7T5LvZfceNSij8TjEjFt/9tn8R1EgnqNPx5n9VFb7EX4AAAAAElFTkSuQmCC)

```mathematica
In[20]:= MeanFilter[rgb, 1]
Out[20]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA0ElEQVR42u3dMQ7DIBBFwTWio4CG+3Jz+wK4BsS8MlXE6EurNHl6H2/MKjGvbfZ5PeR7/rxnCi0NAAAAAnBvuXgDCwAgAAAE4MorqHkDCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAEwBUkCwAgAAAE4NgrqHoDCwAgAAAEwG9BsgAAAgBAAFxBsgAAAgBAAFxBsgAAAgBAAFxBsgAAAgBAAFxBsgAAAgBAAFxBsgAAAgBAAPynvCwAgAAAEIDd+wD7BwRRfGh48AAAAABJRU5ErkJggg==)

```mathematica
In[21]:= MeanFilter[sky, 2]
Out[21]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAAxUlEQVR42u3cSw5FQBBGYe21dtsysiGCeyVtbmIg0Yn6zpxQJ39XSkunaRxyhWLUSkAAAShHu/9bVZAAAkBA0B6w/vQACSAABETtAcveq4IEEAACwvaAThUkgAAQYA6ABBAAAvQASAABICBID5gv34LSzQVPfyRNhV84v/x8+eb+EmAJIgBF54DNHCABBIAAe8KQAAJAgP0ASAABIMAcAAkgAASYAyABBIAAPQASQAAIcF4QJIAAEPCZc0OPRhUkgAAQEJMTbwAj/sVkrd4AAAAASUVORK5CYII=)

```mathematica
In[22]:= MeanFilter[bit, 1]
Out[22]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAz0lEQVR42u3bwQ2AIBREwdXQBi3T5C9EW5ADUcy8s/EygYNZjzHGlYVV1dTzvfet3z/bGb0aAAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAPyztnr3svvOZ/b9ToArSAAACAAAAQAgAAAE4MO11d86/CPmBLiCBACAAAAQAAACAEAAYhcUuyAnwBUkAAAACAAAAQAgAAAUu6DYBckVBEAAAAgAAAEAIAAAFLug2AUJAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAPSgG0HjORzyCGXYAAAAAElFTkSuQmCC)

```mathematica
In[23]:= MeanFilter[byte, 2]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABh0lEQVR42u3dzWrCQBhG4WmJOkS8h9z//bjVbQJZJP4sjEp7AzOLEcXGPmf5LQJ68OXQIn41TfMTElRVlTqH5XKZvK9WK/cQwmKxKLp/B7wVAgggAAT8X6oYY1BBr6+g3PvpE2CCCAABBOBdFVTXtQp64j33/qggEwQCCAABf62CNpuNClJBJggEEAACVJAKUkEmCAQQAAJUkApSQSYIBBAAAlSQClJBJggEEAACVJDaUUEmCAQQAAJUkApSQSYIBBAAAlTQR97v93vyfrlckvfT6ZS8T9PkE2CCQAABIEAFzahqDodD8n48HpP3cRxVkAkCAQSAABX0AVXTtm3Rc1SQCQIBBIAAFfQZVdN1nQoyQSCAABCggh6ooLlXTe75/iNmgkAAASBg7hW0Xq+LKij3a6G5CsrVwvl8Tt77vi+qkd1u99Jqyj0nV3fX69V3xEwQCCAABMyigkp/G720goZhCCXfpcr9rWa/3yfv2+32KVVzu92Kaif3emOMKsgEgQACQMAc+AX03bw9wMzN7wAAAABJRU5ErkJggg==)

```mathematica
In[24]:= MeanFilter[vol, 1]
Out[24]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[25]:= ImageChannels[MeanFilter[rgb, 2]]
Out[25]= 3

In[26]:= ImageDimensions[MeanFilter[vol, 1]]
Out[26]= {12, 10, 8}
```

```mathematica
In[27]:= MeanFilter[chk, 4]
Out[27]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABR0lEQVR42u3dS4qDQBRA0ZdWBEe6PPe/Ap0oCtK9gdTgQZlPe+5QQkVyqELU6GOapt9INI5janu2YRhSn1+W5dLxr/4dfkJvDQAAAAIAQAAACAAAAbhXbfbcRd/3T7c3TVNlh87zTH0++73Z8Utt22YGWIIEAIAA3OooqHTUcbejoHVdn27f990MsAQJAAABACAAAAQAgAAAEAAAAgBAAD6pNvufqdIVpVpXmr7lithxHFXGNwMsQQAEAIAAABAAAAIAQC+szT5v5+q7o68+t1NrP7uuqzK+GWAJAiAAAAQAgAAAEAAACvcFhfuCZAkCIAAABACAAAAQAAACAEAAAAgAAMVbnh1denNE6VnKUelKUyTvUq41fiSfHZ19s4YZYAkCIAAA9C1HQaWyb46If/oesXmezQBLkAAAEAAAAgBAAAAIwKf2B+r4ZmJvGOaWAAAAAElFTkSuQmCC)

### Applications (6)

```mathematica
In[28]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[29]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[30]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[31]:= Binarize[MeanFilter[noise, 2]]
Out[31]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAB1klEQVR42u3dy27DMBBDUbvo//+yu+2iRiXPjB7O4TJIBNcBbylaUs7ruq7jD53nefToZpjuMWeN8/v9d6/3qmWcr4OmyhcwWd8tFu7FUS+ysnAXuc6Kz7bgiwMg6MMRFEkUd5+9++8fSRQRjURc79/IARAkBU2xeYVmJavI5JEDIAiClrLkCshquf6W+9OSADkAgiDocZUasWRWdbwLsjgAgih9IjYyRRyTuqPqa+AACIKgf5GyWgLJQmXWZDAyDgdAEAQtZclPqKY5AIKoayKmmq67PxwAQR+OoIoqWDXd/n4OgCApKMXaqmnrgiCIEuvoXRLILtW0dUEQRI83aKim63owDoAgKWiLjQxvXTXNARAEQcv2PG+qpk3EIIhKt6mqpjkAgmgwglTTjiyDIEpcF9Ry/o9q2gYNCKJFnoippuP3hwMgyERsi55n92qaAyCIujZoZCUQ1TQHQBANPrhVNc0BEERFv6Chmn7Wg3kiBkFUel6QapoDIIiCT8R6U4FqOp6yOACCpKBX7r06Fq6m7RGDIBp2cKtq2rogCKKibaqqaQe3QhANPrhVNZ1bTXMABElB6bgYiZpINR1BR6Su5wAIosddUGTCskKqqUYrB0AQ9egHHV/n0MoZqSAAAAAASUVORK5CYII=)

```mathematica
In[32]:= EdgeDetect[MeanFilter[zone, 2]]
Out[32]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABp0lEQVR42u3dy27EIAyFYaj6/q/sLptZRJ1pAHP5zj6IxDq/TDCmllKi/FMRv4/WWsvu6vG+X4VSJQDJqu8g6Gq9l4cPwE5vHHEABJ2t7yzs3I0/lL8d3uXTMTkAgmRB0RM7M2dQreb2ZBwOgCAIitaLixUXblk44gAIOhxBcfHMadiZAUccAEGyoICdPBxxAARBUKyAnXd+X2fNwY4YBNHSm/Kt8DISU62+CQdAEARFRkneyGxqJEIhCIKotK4LWhE7d+Nf5zBDdTcHQJAsKHoi6IS6oCffjQMgSBa0XDVy7+yIAyCItkTQEWnlDdaUJkIQDUPQiifoP0UHB0AQCYAAkAAIAAmAANBUC7GsRc2Ki0cOgCAIokSUcQAEQdD2mcbMbdM4QAAgqJxUmTxDOSIHQBA5I+aMGAmAk/JOynMABEGQfkH6BUEQ6ZpYdE0kCNI7Go70joYgWvwSHzdouEEDgqhhv6AelsxCU4/5uEcMgmjLHbGZF4Z2xCCItt8Re1K9PHN90XUcDoAgCLIjNhg7fkdDEJUWBzRmaHw6c+NZXRMhiP7SD5bpK7+k0tbtAAAAAElFTkSuQmCC)

```mathematica
In[33]:= ImageDimensions[MeanFilter[Import[Export["/tmp/mathilda_ex.png", rgb]], 2]]
Out[33]= {16, 16}
```

### Properties & Relations (10)

```mathematica
In[34]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[35]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[36]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[37]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[38]:= ImageDimensions[MeanFilter[chk, 3]] === ImageDimensions[chk]
Out[38]= True

In[39]:= ImageChannels[MeanFilter[rgb, 2]] === ImageChannels[rgb]
Out[39]= True

In[40]:= ImageData[MeanFilter[ramp, 0]] === ImageData[ramp]
Out[40]= True

In[41]:= Max[Flatten[ImageData[MeanFilter[chk, 2]]]] <= 1.0
Out[41]= True

In[42]:= Min[Flatten[ImageData[MeanFilter[chk, 2]]]] >= 0.0
Out[42]= True

In[43]:= ImageDimensions[MeanFilter[vol, 2]] === ImageDimensions[vol]
Out[43]= True
```

### Neat Examples (3)

```mathematica
In[44]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[45]:= MeanFilter[zone, 4]
Out[45]= -Image-
```

![32x32 result](data:image/png;base64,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)

```mathematica
In[46]:= MeanFilter[zone, 1]
Out[46]= -Image-
```

![32x32 result](data:image/png;base64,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)

### Applications (3)

```mathematica
In[47]:= ImageData[MeanFilter[Image[{{0., 0, 0}, {0, 1., 0}, {0, 0, 0}}], 1]]
Out[47]= {{0.111111, 0.111111, 0.111111}, {0.111111, 0.111111, 0.111111}, {0.111111, 0.111111, 0.111111}}

In[48]:= ImageData[MeanFilter[Image[{{0.5, 0.5}, {0.5, 0.5}}], 1]]
Out[48]= {{0.5, 0.5}, {0.5, 0.5}}

In[49]:= ImageType[MeanFilter[Image[{{0, 1}, {1, 0}}, "Bit"], 1]]
Out[49]= "Real"
```

## Implementation notes

**Algorithm.** `builtin_meanfilter` averages each pixel over a `(2r+1) × (2r+1)`
neighbourhood. The radius must be a non-negative integer. The key design choice
is that this IS a convolution with a normalised box: the routine builds a `n × n`
kernel of `1/n²` (`n = 2r+1`) and runs it through the shared
`convolve_dispatch`, rather than through a separate averaging loop — two
implementations of one identity is how the identity quietly stops holding. A full
rectangle factorises, so `convolve_dispatch` takes the separable path and the
cost is `kw + kh` taps per pixel per axis rather than `kw · kh`. A volume takes
the rank-3 path (`mean3_run`). Border reads clamp to the nearest edge pixel, the
same `"Fixed"` padding every convolution here uses.

**Data structures.** A `n × n` flat `double` box kernel; `src`/`dst` flat
height · width · channels unit-scale buffers. The result is a `"Real"` image
(`image_build_real`). No bespoke accumulator — it is the convolution core.

**Complexity / limits.** `O(width · height · channels · (kw + kh))` via the
separable path, independent of the kernel area. Radius is capped at 256. The box
is normalised (unlike `BoxMatrix`, whose entries are `1`), so the output is a
true mean rather than a sum.

**Attributes:** `Protected`.

## References

**See also:** [Image3D](../../image-processing/Image3D/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)
- Tests: [`tests/test_signal_filter.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_filter.c)

## Notes & additional examples

### Notes

`MeanFilter[image, r]` averages over a `(2r+1) × (2r+1)` neighbourhood. This *is*
a convolution with a normalised box, and it is implemented as one rather than as
a separate averaging loop — two implementations of one identity is how the
identity quietly stops holding.

Being a full rectangle, the box kernel is separable, so the cost is `kw + kh`
taps per axis rather than `kw · kh`, independent of the window area. Border
pixels use the same `"Fixed"` (replicate) padding the convolutions use, and the
result is a `"Real"` image. Contrast with `BoxMatrix[r]`, whose entries are `1`
and unnormalised — convolving with it is `(2r+1)²` times too bright.
