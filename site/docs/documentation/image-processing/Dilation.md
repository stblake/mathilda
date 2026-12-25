# Dilation

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Dilation[image, r]`**

gives the maximum over a (2r+1) x (2r+1) square neighbourhood (max f(x - b): an element is stamped as written); Dilation\[image, elem\] uses the SUPPORT of the matrix elem -- its nonzero positions -- as the neighbourhood. This is flat morphology: the element's values do not enter the maximum, which is what keeps Dilation\[img, BoxMatrix\[1\]\] and Dilation\[img, 1\] the same operation. Padding replicates the border, the same rule the convolutions use, which is what makes Dilation \>= image hold at the edges too. A full rectangle is separable for the maximum exactly as for a sum, so it costs kw + kh comparisons rather than kw \* kh. A "Bit" image gives a "Bit" image; other types give "Real".

## Examples (43)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (7)

```mathematica
In[1]:= ImageData[Dilation[Image[{{0., 0., 0.}, {0., 1., 0.}, {0., 0., 0.}}], 1]]
Out[1]= {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}}

In[2]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[3]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];
```

```mathematica
In[4]:= Dilation[disk, 1]
Out[4]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3dAQqEMAxFwR/x/leOl9A20nkXEBxSShbcStLRti6vAAAAAQAgAAAEAIAAANC67l0P7p61gqoqE+AIEgAAAnBS9dYvYtNuNX+5NZkARxAAAQAgAAAEAIAAAFAG74JO2/l8vSMyAY4gAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAIrvBflekAAAEAAAAgBAAAAIAABl3S4o/kHDBDiCBACAALgFyQQAEAAAAgBAAAAIAAABmNgDNvgVt7gWgnMAAAAASUVORK5CYII=)

```mathematica
In[5]:= Dilation[disk, 2]
Out[5]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3d0QmAMAxF0Rdx/5XjDAraRs5dQPCQUvKhlaSjZR1eAQAAAgBAazrffkD37EtWVZkAR5AAABCAP1Z3d0HTbzW73ZpMgCMIgAAAEAAAAgBAAAAoG+yC7Hy+2RGZAEcQAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEDx7WjfjhYAAAIAQAAACAAAAQCgPN8Fxd9UTYAjSAAACIBbkEwAAAEAIABTuwDNXRW3OaQGDAAAAABJRU5ErkJggg==)

```mathematica
In[6]:= ImageDimensions[Dilation[disk, 2]]
Out[6]= {16, 16}
```

```mathematica
In[7]:= Dilation[bit, 1]
Out[7]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAm0lEQVR42u3RAQ0AAAjDMMC/5yODhHQS1k6S0lljAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwIcWDdQEvLmeTUQAAAAASUVORK5CYII=)

### Scope (21)

```mathematica
In[8]:= ImageData[Dilation[Image[{{0, 1, 0, 0}, {0, 0, 0, 0}}], 1], "Bit"]
Out[8]= {{1, 1, 1, 0}, {1, 1, 1, 0}}

In[9]:= ImageType[Dilation[Image[{{0, 1, 0}, {0, 0, 0}}], 1]]
Out[9]= "Bit"

In[10]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[11]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[12]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[13]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[14]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[15]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[16]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[17]:= volb = Image3D[Table[N[Boole[x <= 6 && y <= 5]], {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];
```

```mathematica
In[18]:= Dilation[chk, 1]
Out[18]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAArklEQVR42u3Wuw0AIAhAQTDsvzIuYOmvuFdScsGYEdGxqHs51uaGFQAAIAAA9Kby23EBAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABAABAAAAIAAABACAAAAQAgAAAEAAAAgBAAADoWGUFd8pMF+AJEgAAAvBTE4djB8D0rkmfAAAAAElFTkSuQmCC)

```mathematica
In[19]:= Dilation[ramp, 1]
Out[19]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAp0lEQVR42u3RsREAIAwDscAG3n9YWIB0uaPRly6tleTUoyRln9u7dulrAAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAAAAXAAAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQDNdF64EvI9JOI4AAAAASUVORK5CYII=)

```mathematica
In[20]:= Dilation[noise, 2]
Out[20]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABWklEQVR42u3dsYqDQBhF4d9FUOx8/8cTbK0UrUwXhDWwyiS6me9USTNMONxbXENS9H2/xg5N08RZ5nlOcs6yLF9/n5/ApRBwMWXbtskjeTSeryri6Dnb+0gACCAABBAAAggAAQSAAALwizKHD1nX9fP1NE1xdmuqqirJOdv7SIAKyryChmF4vjk6Tb8jkqkq4r9M0xJAAAEggAAQQAAIIAAEEIAPUm73kzBNx6d3MAlQQZ6I3fZpUQ7TtAQQQAAIIAAEEAACCAABBCB8OzpymaYlQAWpoF1M0xKggkAAASCAABBAAAggAASEOTpM03FiBwu/Ha2CsFdB2+iFaVoCVBAIIAAEEAACCIAtKL58d5IAFaSCcOHuJAEqKG+KcRzX8E+pLyvi3edLgAoiAAQQAAIIAAEEgAACEDeeo++84aS6T/zhK5qp7iABKihviq7rVrVz3X0kQAXlzQPdfKpE+B3uHQAAAABJRU5ErkJggg==)

```mathematica
In[21]:= Dilation[rgb, 1]
Out[21]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAyUlEQVR42u3YMQ6AIBBFwcXQwxE4qjeXC0Bh5RLnlVbGyU82ljHuJ1b1iFTPW7L3eft80xX6NAAAAAjAf6vdN7AAAAIAQABcQbIAAAIAQABcQbIAAAIAQABcQbIAAAIAQABcQbIAAAIAQABcQbIAAAIAQACOvYKab2ABAAQAgAD4FyQLACAAAATAFSQLACAAAATAFSQLACAAAATAFSQLACAAAATAFSQLACAAAATAFSQLACAAAATAFSQLACAAAAQAgAAAEAAAApCxCTcCBFlHsZvAAAAAAElFTkSuQmCC)

```mathematica
In[22]:= Dilation[byte, 1]
Out[22]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABBElEQVR42u3dMarEIBRGYRMCVm7C6nbuf3VmA7EIBIL6nfJWM3Pw5xQP3hERPT2Qc07u391HnAm/QgABBICAfblKKSpFBZkgEEAACFBB6kUFmSAQQAAIUEHuKsgEgQACQIAKcldBJggEEAACVJC7CjJBIIAAEKCC3FWQCQIBBIAAFeSugkwQCCAABKggdy/ABIEAAkCACnL3AkwQCCAABKig5avGCzBBIIAAEKCC9qwaL8AEgQACQIAK2rNqen/8t2wpIrwAEwQCCAABKmiBqmmtvfr8o9/ZCzBBBIAAArBbBa1aNf462gSBAAJAwCwVNPsXGFVNrXWKWvMCTBABIIAA/MQN6Ngh3twUmhgAAAAASUVORK5CYII=)

```mathematica
In[23]:= Dilation[vol, 1]
Out[23]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[24]:= Dilation[volb, 1]
Out[24]= -Image-
```

![12x10x8 volume](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQQAAAEECAYAAADOCEoKAAADcklEQVR42u3dQU7CQBSA4aLurIZz9ABzk56yB+AOPcDsewMSu8W4InGhqMHCzLzv27GjHfLn8QjQdQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAANRk5xbUY13Xt8+P+75/cVcQhKAB+I4wIAjBIyAMCIIAiAKCIALCgCCIgDAgCAIgDAiCCIgCgiAAwoAgiIAwIAgCIAwIggiIAoIgAsKAIAiAMCAIIiAMCIIAiAKCIALCgCAIAMIgCCKAMAiCCCAKgiAACIMgiADCENxDCU9inuejGHTNfMrjLAXhajnnU8755Eh8/IsgCINpAUG4HAbHIwwIgmlBGBAEYbBfQBCEwbSAINgvIAyCYFpAGARBGLBfEARhwLQgCPYLCIMgmBYQBkEQBuwXWvEU4SLPURiG4dGR1+VwODy7C4KwWRhEQQQQBNOCACAIwiACCIIwCACCYL8gAgiCaaEr5wdWp2l6dycEQRhMAZ0YCIIweCuAINgvCACCYFoIMy2IgCAQOAwCgCAED4MIIAiB9wsCgCAEnxZEAEEIHgYRQBACh0EAEITg+wURQBACTwsCgCAED4MIIAiBwyAACELw/YII0PkZdvypDIIACAIgCIAgAIIACAIgCIAgAIIACAIgCIAgAIIAIAiAIACCAAgCIAiAIACCAAgCIAiAIACCAAgCIAiAIACCAAgCIAiAIACCAAgCIAiAIACCAAgCIAjbSyntU0p7xwGCIAwgCJfD4GhAEEwLIAjCAIIgDCAI9gsgCKYFEARhAEEQBhAE+wUQBNMCCIIwQEt2US50nudjic9rWZZXL8OfjePom7mC0H4UBEEEBEEYBEEABEEYBEEEBEEYBEEABEEUBEEEBEEYBEEEBEEYYgdBAARBGIIHQQQEQRQCB0EABIGNw1B6EERAELhhGEoLggAIAncMQwlBEAEEoZAo3CsIIoAgFBiGWwVBABCECsKwZRBEAEGoLAz/GQQBQBAqj8K1QRABBKGhMPw1CAKAIDQcht8EQQQQhCBh+CoIAoAgBI3COQgiAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAALCRD9i5Ra9dodX0AAAAAElFTkSuQmCC)

```mathematica
In[25]:= Dilation[disk, 3]
Out[25]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAy0lEQVR42u3dsQ3AIAxFwe/sv7MzAUUkBEHcG4DmZITcUEk6E+qecswxVdWUc55oawAAABCAe6vRK+i2V82uV5MJcAUBEAAAAgBAAAAIAAAtrNrSxwQAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABiH/E/CNmAlxBAgAAgAAAEAAAAgBA+cku6Gu37Y5Gux0T4AoSAAACcEgv63wUtO573XoAAAAASUVORK5CYII=)

```mathematica
In[26]:= Dilation[disk, 4]
Out[26]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAm0lEQVR42u3RAQ0AAAjDMMC/5yODhHQS1k6S0lljAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwIcWDdQEvLmeTUQAAAAASUVORK5CYII=)

```mathematica
In[27]:= ImageChannels[Dilation[rgb, 1]]
Out[27]= 3

In[28]:= ImageDimensions[Dilation[vol, 2]]
Out[28]= {12, 10, 8}
```

### Applications (4)

```mathematica
In[29]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[30]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[31]:= Binarize[Dilation[noise, 1]]
Out[31]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABgUlEQVR42u3cUUoEQRAE0Rrx/lde/2R/REHXqcx+dYChpYigOxa8ZuYxN8/j8f0Rruuq/M7bmFvHAm6e922K+KvzpHwHARREQWvRfvU3EWAsIOIW9J/zfJv6jXZ+civb8B0EUBAFVaKdcgYEUNDZc23I0SenaQRQkFvQWkWckKYRQEEUFIH2lKZpBFgABe19JR6QphFAQRRU/6vT5jMggIJGjt56uNY0jQAKMp+3oK+w2oZ2a5pGAAV5iMWhPUVpGgEWQEEZL8bSNI0ACjpcQU1JeQLTNAIoaOTohIO2pmkEUJAcHYd2U5pGAAVpQdFoT3iaRoAFUFDe67EoTSOAguTolypipGn/L4iCTH6Obk3TCKAgD7FotNP7FQIoyC9ilWinpGkEWIBbUPZLMjxNI4CCKKg+Kc+yNI0ACjLRObopTSOAgtyCatBO7FcIoCA5etp/ddqcphFgAW5BPa/KwDSNAAqioKOS8ixL0wigoJGjW/6YxH6FAAqyAGMBFmBumg9R8frmb3c5BAAAAABJRU5ErkJggg==)

```mathematica
In[32]:= EdgeDetect[Dilation[disk, 1]]
Out[32]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA60lEQVR42u3dWw6EIAxA0daw/y3jCvwgAaVy7gbmcVLSjNHJiOihz7p8BQAACAAAAQAgAAAEAIDeq61+gd5r/9SUmSbAESQAAATgj+WsK2Kj287q7aLK+zcBjiAAAgBAVbag6tvObtuRCXAEARAAAIriV8Sqbzujn2vWlT4T4AgCIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAoNjgHrGne6ZOu1PeBDiCBACAAISnJnpqoglwBAkAAAE4YAvyDxomwBEkAAAEwBYkEwBAAAAIAAABACAAAARgy27Pkie7EzkG2gAAAABJRU5ErkJggg==)

### Properties & Relations (6)

```mathematica
In[33]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[34]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[35]:= ImageData[Dilation[disk, 0]] === ImageData[disk]
Out[35]= True

In[36]:= ImageDimensions[Dilation[disk, 3]] === ImageDimensions[disk]
Out[36]= True

In[37]:= ImageData[Dilation[Dilation[disk, 1], 1]] === ImageData[Dilation[disk, 2]]
Out[37]= True

In[38]:= Max[Flatten[ImageData[Dilation[bit, 1]]]] <= 1.0
Out[38]= True
```

### Neat Examples (2)

```mathematica
In[39]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[40]:= Dilation[zone, 2]
Out[40]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAFEklEQVR42u2dyUpjURCGj/M8i6DijKCIOCx8AJ/UJ3HlIisHRFyIoggqYpziPKUXDdVf0+eYe83NTWv+f1UEW+856fpSdapOpWplZSXvPJqamjJ7ZmbG7NbWVpeW3t7ezH56ejL7+fnZ7IaGBrMbGxvNrq2tTe057+7uzN7Z2TF7cnKy4L+tdlJZpTegzPrLT2dnZ73Yqaur0059oubmZrPn5+fNvr+/lwcIQdLnCApFO2lGET9qQ7FvLS0tBXEkDxCCKltVuVwu7/s0D75j1V9/zz4+Pryv53I5sy8uLsw+Pz83O5vNmn1zc2N2R0eH2T09PWb39fWZ3dvba3ZbW1tq66IeHh7MXltbkwcIQdJvBOXz+Xxaf4yoOT4+Nvvg4MBr82eIoxCCiJ2hoSGzx8fHvTZ/JoSmUuj09FQeIARJxSMoyqc/3W13d9fs7e1ts4+OjpwvEqupqfnywt7f370RyMjIiPOdfU1PT5vd399f0miQzyYPEIKEoEQQxF9zeHho9vr6utkbGxveiKWzs9PspqamxBH0+Pho9vX1tTeyWlhYMHtxcdHs0dHRP5tVVZV44iYPEIKcKmJJiNjJZDLeCIeRBs9n2tvbna+wnhSCWNC/vb11vrOjvb09s19eXry/c2xsTB4gBEn/D4KYZDHaIXYmJibMHhgYMLu7u9v5Kkf19fWJRxpECiMu9jjx7+7v73tfJx4HBwe//r8e65IHCEFCUCx3ZnGZZztMshjtEDtMvniMTNdmDxITn7hiYvj6+hqrfZHI4rq6urq8kRsRGheb8gAhSAiKJVapeKQcKoIz2iF2QpEPk6+kEETUhJI7dmKz25nr4nqJVvZWyQOEIClxBLGYzqI5Ey52BYciBEYgxA4RUUzyFVIIZTwv4nPy+Zm4bW5ueveBSRkxKw8QgqREEMR2QboeC+isZIVQwySL0QixU0zkE+XshX+XzxM68+G6uF7uAxNPIUgIkmIhiAlISCxeMxELVa+i4KUUqIkbEYWK7KG10A61TbLvKEpFTx4gBFU4gliwDomXI+huw8PDFbtxocsj3E8md/IAIUjyIoiDL0LihQjalazQnnA/hSAhSCqIIM7bCYnnG3HPOn6qQnsSZT/lAUKQZAjieU5IoRvolSzuA/cnyn7KA4QgCfXw2ljuxtvlZ2dnzlfgph26R5biBX0X6heizecMrYU294H7E3fOkjxACFJRvqDYashhFyxM8yooj2TZacwuZbpqUtc/XYTubmKEz8Pn5PNzXbxxz33g/sgDhCApcQRxlg5djwVo3kDnVVC29kW5glqK7mhiJ4QaXjzh83NdXC/3oZhZQ/IAIUgIiiUmIJy3s7q66j0b4VXQUJJCRJT6jhixw0rW5eWlKzS5cXl52bsP8gAhSCopgpgc8ROfXcFXV1fON/iCXccucCcrzZvyjHaInZOTE+drO+QcIa43qSmL8gAhSAj6sjhdkGO+6PIcfMHXeRW0XPOCGO0QO0y4uK4o0xQ1skwIksoysozTBSlGNd99aqI8QAiSnGZHa3a0JAQJQU7foOH0DRpCkKTvEdP3iElC0LdGUCaTyfvGjqXZOui++XfKhzrA+fz6NlUhSPIiKJvNehMxFsrZq5MmgorJEdOcR0QEhTrA5QFCkOTiVMT4qc2qFlsNpX+TLDYeRJkqIA8QgoSgguLZxdzcnPOdt4SijjSjplJENaGojOdUW1tbZi8tLckDhCApsn4B14OWaR67BAcAAAAASUVORK5CYII=)

### Applications (3)

```mathematica
In[41]:= ImageData[Dilation[Image[{{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}], 1]]
Out[41]= {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}}

In[42]:= ImageData[Dilation[Image[{{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}, "Bit"], {{0, 1, 0}, {1, 1, 1}, {0, 1, 0}}]]
Out[42]= {{0.0, 1.0, 0.0}, {1.0, 1.0, 1.0}, {0.0, 1.0, 0.0}}

In[43]:= ImageType[Dilation[Image[{{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}, "Bit"], 1]]
Out[43]= "Bit"
```

## Implementation notes

**Algorithm.** `builtin_dilation` is `morph_builtin(res, MORPH_DILATE, two_pass =
false)` — the pointwise **maximum** over a structuring element.
`Dilation[image, r]` uses a `(2r+1) × (2r+1)` square; `Dilation[image, elem]`
uses the **support** of the matrix `elem` — its nonzero positions
(`morph_support`), so the element's values do not enter the maximum. This is
*flat* morphology, which is what keeps `Dilation[img, BoxMatrix[1]]` and
`Dilation[img, 1]` the same operation. A full rectangle is separable for the
maximum exactly as for a sum (max over a rectangle = max over rows of the maxima
over columns), so `morph_separable` does a row pass then a column pass, and each
1-D pass uses the **van Herk–Gil-Werman** trick: block the line into runs of `k`,
keep a prefix and a suffix running maximum per block, and any width-`k` window is
`max(suffix at its start, prefix at its end)` — three comparisons per pixel
*regardless of the radius*, which is what makes morphology usable at large `r`.
The fast path is exact (max is associative and idempotent) and a test asserts it
agrees bit-for-bit with the naive `morph_direct`. An arbitrary (non-rectangular)
element falls back to `morph_direct`. Padding replicates the border, the same
rule the convolutions use, so `Dilation >= image` holds at the edges too.

**Data structures.** Flat `double` buffers; the element is an `unsigned char`
support mask plus a `full` flag. The separable path uses padded scratch lines and
`pre`/`suf` arrays sized to the longer axis plus the kernel. A `"Bit"` image
gives a `"Bit"` image (`image_build_typed`, since a max of stored 0/1 values is
itself 0/1); every other type gives `"Real"`.

**Complexity / limits.** Separable full-rectangle: `O(width · height · channels)`
amortised, **independent of `r`**. Arbitrary element: `O(width · height ·
channels · |support|)`. A volume takes the rank-3 path, with an integer radius
only (an arbitrary 3-D element is not separable).

**Attributes:** `Protected`.

## References

**See also:** [Image3D](../../image-processing/Image3D/)

- J. Serra, *Image Analysis and Mathematical Morphology* (Academic Press, 1982).
- M. van Herk, *A fast algorithm for local minimum and maximum filters on rectangular and octagonal kernels*, Pattern Recognition Letters **13** (1992) 517-521.
- J. Gil and M. Werman, *Computing 2-D min, median, and max filters*, IEEE TPAMI **15** (1993) 504-507.
- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`Dilation[image, r]` gives the maximum over a `(2r+1) × (2r+1)` square;
`Dilation[image, elem]` uses the support (nonzero positions) of the matrix
`elem`. This is **flat** morphology — the element's values do not enter the
maximum — which keeps `Dilation[img, BoxMatrix[1]]` and `Dilation[img, 1]` the
same operation.

A full rectangle is separable for the maximum, and each 1-D pass runs in three
comparisons per pixel by the van Herk–Gil-Werman algorithm, so the cost does not
grow with `r`. Padding replicates the border, so `Dilation >= image` holds at the
edges too. A `"Bit"` image gives a `"Bit"` image; other types give `"Real"`.
Together with `Erosion`, `Opening` and `Closing` it satisfies
`Erosion <= Opening <= image <= Closing <= Dilation` pointwise everywhere.
