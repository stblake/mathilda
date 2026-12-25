# Erosion

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Erosion[image, r]`**

gives the minimum over a (2r+1) x (2r+1) square neighbourhood; Erosion\[image, elem\] uses the support of elem. Dual to Dilation: for a symmetric element, Erosion\[f, k\] equals 1 - Dilation\[1 - f, k\] exactly, which holds at the border only because the replicate padding is itself self-dual. A radius beyond the image is the whole axis, so any radius is accepted. A "Bit" image stays "Bit"; other types give "Real".

## Examples (41)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (7)

```mathematica
In[1]:= ImageData[Erosion[Image[{{1., 1., 1.}, {1., 0., 1.}, {1., 1., 1.}}], 1]]
Out[1]= {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}

In[2]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[3]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];
```

```mathematica
In[4]:= Erosion[disk, 1]
Out[4]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA0ElEQVR42u3bAQqAIBBFwb/R/a9sNwgEY03mnSAcVkSskoyorcsSAAAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIDWd//lQ8eYe75UVSZAAAAIAAC9HBa6XkfPnmo+X4imU5MJsAUBEAAAAgBAAAAIAADloLug3e58drsjMgG2IAACAEAAAAgAAAEAoHgX5F2QAAAQAAACAEAAAAgAAOWcu6D4U94EABAAAADkFGQCBACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAABa2QMKHxW3HN4sXQAAAABJRU5ErkJggg==)

```mathematica
In[5]:= Erosion[disk, 2]
Out[5]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAsElEQVR42u3cwQnAMAwEwbuQ/ltWegiY2GG2AuFBT7lJJvqsyxMAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABAKD33bsNNLP2ZK2tDRAAAAIAQAAAABAAAAIAQAAACAAAAQAgAAAEAIAA/L3G39E2AIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAnNoDA64Fv4KD3CEAAAAASUVORK5CYII=)

```mathematica
In[6]:= ImageDimensions[Erosion[disk, 2]]
Out[6]= {16, 16}
```

```mathematica
In[7]:= Erosion[bit, 1]
Out[7]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAm0lEQVR42u3RAQ0AAAjDsIN/zyCDhHQS1koy0VltAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwIcWi54BvzXkqDQAAAAASUVORK5CYII=)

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
In[16]:= Erosion[chk, 1]
Out[16]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAsklEQVR42u3dwQnAMBADwVNI/y0rDfhrAvZsCRoO/HNmpqPtteuZH9P8GwAAAATg3uIV5AIACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAANC23nb9pXwS67gAAAIAQADO7QNIUwi83EnDCgAAAABJRU5ErkJggg==)

```mathematica
In[17]:= Erosion[ramp, 1]
Out[17]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAApUlEQVR42u3RsQ0AIBADscAG2X9YmAHpJRpfmTJeSU4eamsf3Hf0NQAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAACACwAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABAKCZLhBRBIloT+nLAAAAAElFTkSuQmCC)

```mathematica
In[18]:= Erosion[noise, 2]
Out[18]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABUklEQVR42u3cvWqEUABE4TEEvNjp+7+fpZ1otWlCsMgPMRpd/U61xSorhxncKW7Vdd0j70zTlLU0TfPxeZ7nTe5z1d+z5CU4FAIO5vWqD9b3/epru67b5D5t20qACsK3VEkeV3zDOdsblASoIBBAAAggAAQQAAIIAAExR+9GKSVrd6FxHLPFLvTVfSRABeFXFbR3JI+qCAkAAQQQAAIIAAEEgAACQEBsQTFN5992MAlQQSroVJG8wzRd17UEqCAQQAAIIIAAEEAACCAAMUfnFtP0MAwSoIKQJKlKKbc9suwMzysBKogAEEAACCAABBAAAghAzNG5yzQtASoo5ug8wdnLV52mJUAFEQACCAABBIAAAkAAAYg5OneZpiVABcUc/dOXTNP7Pa8EqKCbvwUtz655xuPfJQAEEAACCAABBIAAc3SuNU3nD9vU8k+uBKggfMYbDVu/YggduK4AAAAASUVORK5CYII=)

```mathematica
In[19]:= Erosion[rgb, 1]
Out[19]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAwElEQVR42u3YMQoAIQxFQRX75MjeXM9gJcF55VbLDh/C9sy1201Z5HnUeM/R9DQAAAAIAAABACAAAATgr2b6BhYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACIArSBYAQAAACECpKyh8AwsAIAAABMC/IFkAAAEAIACuIFkAAAEAIACuIFkAAAEAIACuIFkAAAEAIACuIFkAAAEAIACuIFkAAAEAIACVOkTxBDnavSmdAAAAAElFTkSuQmCC)

```mathematica
In[20]:= Erosion[byte, 1]
Out[20]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA8ElEQVR42u3aMQqAMBAF0axIUqXLPXL/02lnKQiK6L4ptx3yGcQYY2zlAq019xvvS8GrEEAAASCAABBAAAggAATkYu29F9+CfAsyQSCAABCgglSQCjJBIIAAEKCCVIoKMkEggAAQoILUiwoyQSCAABCggtxVkAkCAQSAABXkroJMEAggAASoIHcVZIJAAAEgQAW5qyATBAIIAAEq6I/3OacXYIJAAAEgQAWpmoOI8AJMEAggAASooIRV4wWYIBBAAAhQQTmrptZa/BdkgkAAASBABeWrGn9HmyAQQAAIUEHn97d4umpUkAkCAQSAgI+wA+/2FW1zToDTAAAAAElFTkSuQmCC)

```mathematica
In[21]:= Erosion[vol, 1]
Out[21]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[22]:= Erosion[volb, 1]
Out[22]= -Image-
```

![12x10x8 volume](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQQAAAEECAYAAADOCEoKAAADL0lEQVR42u3czW3CQBCAURPl6CLyc3MB7sRVugD3sAXsjUjuweeQQ4SUgBQJiO21570TN9Cu9DGMkKsKAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACA/Ts4gnlM0/Rxfl3X9ZsTQRACR+CSKCAIgQMgDAiCCAgDgiAAwoAgiIAoIAgiIAwIggAIA4IgAsKAIAiAKCAIIiAMCIIACANsNQjRIiAMCIIIiAKCIADCgCCIgDAgCN9SSsemafxrUhhY2VMpHyTnfMo5n1yJSQtBEIYZoiAMbD4IP8PgeoQBQTAtCAOCIAz2CwiCMJgWEAT7BWFAEEwLwoAgCIP9AoIgDKYFBMF+QRgQBNOCMCAIwmC/gCAIg2kBQbBfQBgEwbSAMAiCMGC/IAjCgGlBEKKHwSkIQ3TPjuA6Cp7vWN39LMe+7z+dhCAIQ1DDMLycX4uBIAhD8AggCCHDEDkKAiAIBJ8WREAQCBwGAUAQgodBBBCEwPsFAUAQgk8LIoAgBA+DCCAIgcMgAAhC8P2CCCAIgacFAUAQgodBBBCEwGEQAAQh+H5BBKg8IAUPZUEQAEEABAEQBEAQAEEABAEQBEAQAEEABAEQBEAQCtC27burAEH4FQVhAEEQBhAEPyNAEEwLIAjCAIIgDCAI9gsgCKYFEARhAEEQBhAE+wUQBNMCCIIwgCAIAwjC/sPgykEQTAsgCMIAgiAMIAj2C/CYgyO4llI6LvVe4zi+7unsuq7zJSMIwhA1CAIgCMIQPAgiIAiiMFMUthAEARAEFgpDqUEQAUFghTCUFAQRQBBWDsOaQRAABKGwKCwdBBFAEAoOw9xBEAAEYUNhmCMIIoAgbDQM/xEEAUAQdhKFe4MgAgjCDsNwSxBEAEHYeRj+CoIAIAjBwnAZBBEA0wIAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA3OYLQloltxPqbckAAAAASUVORK5CYII=)

```mathematica
In[23]:= Erosion[disk, 3]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAr0lEQVR42u3csQ0AIQwEwbsX/bds4g+JENJsBRYjh6ZJJrrW5wkAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAA6Kz1yqAzZwf9bW2AAAAQAAACAEAAAAgAAP1r/JpoAwAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAATgpTaLCQW/Z1c5+QAAAABJRU5ErkJggg==)

```mathematica
In[24]:= Erosion[disk, 4]
Out[24]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAm0lEQVR42u3RAQ0AAAjDsIN/zyCDhHQS1koy0VltAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwIcWi54BvzXkqDQAAAAASUVORK5CYII=)

```mathematica
In[25]:= ImageChannels[Erosion[rgb, 1]]
Out[25]= 3

In[26]:= ImageDimensions[Erosion[vol, 2]]
Out[26]= {12, 10, 8}
```

### Applications (4)

```mathematica
In[27]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[28]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[29]:= Binarize[Erosion[noise, 1]]
Out[29]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABmklEQVR42u3dSw7CMAxFUQex/y2XKTMqSKk/x/NaQtG9cl9IuiLiiC/rOD4/utZq2WdXPULdWhbAAlgAZQHm1jozBf1zKrjkRyaeoBBAQbPrOe0la5eydvVBAAVRUEu0M/REAAWprxV0F5JX1/s09ctv3PVyigAKGq6gbEh26nPmWQRQkCkoFZJX98mWXyGAgoYrqOv/dqrkVwigIFNQ6Ui5ejSNAAqioLS7RTEgmkYABYmjt2tHNH3+WQRQkCko7W5RDIimEUBBFNT+SGnm3AkBFGRHrE2kXDGaRgAFmYJKHGSIptE0AiiIgkocZOjaBwEUNLvWcYKlbNd8dbrQAwEUZAoaddthttwJARQkjo6OkXKVaBoBFGQKKnfHTjSKphFAQRRU7o6dTn0QQEEhjr4jthVNI4CC1MZjqqJpBFCQ+sMBDdG0HTEKUo13xGJYNI0ACjIFlb7+vXofBFBQ+JRhl48jV4ymEUBBriwrff179WgaARTkRWxUpJwtmkYABYmjo8uXSaNgNI0ACjIFtfkyacU+CKCg2fUCPMcUD8rEtt8AAAAASUVORK5CYII=)

```mathematica
In[30]:= EdgeDetect[Erosion[disk, 1]]
Out[30]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA5klEQVR42u3b0QnEIBBF0Tch/bdsKsiHEHGC5xawG/YwIsatJCPa1uUnAABAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAB9393tgcZYe02pqkyAAAAQAABKatft6NndzuzuZfXnmwBLkAAAEAC7oH/tRro9jwmwBAEQAADKYW/Edp29vH3v6jdxJsASJAAABACAAAAQAAACkIPPgt7OXrq9ETMBliABACAAcS/I7WgTYAkSAAACYBfkn/ImwBIkAAAEwC5IJgCAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAAC0KsHcg8nuxPZ940AAAAASUVORK5CYII=)

### Properties & Relations (6)

```mathematica
In[31]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[32]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[33]:= ImageData[Erosion[disk, 0]] === ImageData[disk]
Out[33]= True

In[34]:= ImageDimensions[Erosion[disk, 3]] === ImageDimensions[disk]
Out[34]= True

In[35]:= ImageData[Erosion[Erosion[disk, 1], 1]] === ImageData[Erosion[disk, 2]]
Out[35]= True

In[36]:= Max[Flatten[ImageData[Erosion[bit, 1]]]] <= 1.0
Out[36]= True
```

### Neat Examples (2)

```mathematica
In[37]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[38]:= Erosion[zone, 2]
Out[38]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAFXUlEQVR42u2dSUskTRCGs6fbVtz3DdwbBEXw4MWL4G/2R+hBRBE9iTvu+4Z7z2G+L+YZJhNrrKrWpt84vZeuzsrueIiMiMzM5PP5ovvP3t7e3GdtaGjI9PT0tOmpqSnTe3t7pk9OTkxfX1+bfnx8dEmMJ5vNmq6pqTHd1NRkurOz03RfX5/pxcVF0/Pz86a3trYSGQ/th5N9qekH+GLLxXHzKDY3N2f66OjIi52HhwfTr6+vpt/f3z//z/rx+7+Vy+VM19bWenHU3d1tuqenJ/F5CM2zPEAIqmzLZLPZYhIPYhSUyWRMn56emr6/v/eiplgslu6FMTaiqa6uznRHR4d3bP8aBUXBuzxACBKCip9dRExMTJje3d01fXl56UVN2YSGQFNLS4vp/v5+06urqx9iRwgSgmSJI2h8fNz05uam6ZubG+9nSxnhpBEp0RobG00PDw+bXltbE4KEIFl6CJqcnDS9sbHhfPmcSjPmkQqFgunl5WUhSAiSRUdQoVD4EEFEzdnZWVlHOGlESu3t7V40EdfyACFI5rMcC+i0hYUF58vtfFVOprq62qufnp68upQ5KM5Pc3Oz8+WR5AFCkMzr5ezbYQGdlaw03JlRBAvo9fX1XnembmhoMH17e2v66urKq+/u7pyv0B8niuNnOT+cN+bN5AFCkMyLILYLsm+HBfQ0rKqqynRbW5vz9eSwV4eFcuKIqKH7810ODw9Nn5+fm35+fk78vThvXMDOzs7KA4Qg2d8ICnUpJxX5MNohdrq6ukwPDAyYHhwcdL6OZXYyhxDEd2ltbXW+dkQu7o6Pj02/vLwkEh1x3jif1DMzM/IAIUj2yyNDXcpJpZq5yGK0Q+yMjo46X7GbCGLKl8VxNgPw+VzQMXcUwgXxFadjnPPG+eQ8c8OIPEAIqnAEcU9WGjkfooCLLEY7xM7IyIjp3t5eb1TDTmZGRPyufD7vHQ9T1kRECBdxjPPJeeZ3yQOEIO0Rc0nsyQpVsogI5nYY4VATO1x8sdjNKIKa30tjzoep6YuLC+fLEYU2kvyrcT5DLYvyACGowhGUxkO58CGCmFImXrjIYrRD7DDyYYQT2jxCdBA7/N5Qipu9T2kX9+UBQpAQlCqCWEAPFdmZ2yFqGOEQO6Foh9EFn8PnRyn0c/xpVwblAUKQEJS4Md8SpW+HKWVigQgKRTtcZDHfQnTw+aExcJwcvzxACJKVNYJCfTusQIUqWVGiHWKHaWTmebiw4vdyPBynECQEyUqGIEYXLKC7hCpBdG22CzLnE6WSxWdykcVoh9g5ODhwvtMaQ62YHGdS+R/OJ+f5jznXf1AIqmwERakoxTGmgtmlzHbBUN9OqJIV6gtitEPU8FCR7e1t73j4/DT2uHGe+e7yACGowhHEqhNdgxFFnDZFFqZZ+A7hjougUCUrSnc0EUTs7OzseMeTVEMCu8FDh8Ry8SgPEIIqHEGh3hsuUrh5wcXoFmZUw80RXPiwbY8YLJc9YkQr55N6ZWVFHiAEyX55DNsC2Tq4v7/vdfOkjFhj9EIEERdp7JRPw5inInaWlpbkAUKQ7G8E8cIabqBg1EEXZjUqqcMu+ExWtZhqZp7nO5wXxAUX08uct/X1dXmAECTTqYk6NVGmH+DbRkFRLqbh2dHMn1Ty2dGsyvFmDZ4dLQ8QgmS6QUM3aMj0A+geMd0jJg8QgmS6TVW3qcr0A5QLguKcHMjIYWxszH10kOl3uFOempWsOLeHhKJHeYAQJPPuEYuDnSjGI9xDOGLncJzx8L24OSKEnVDfTlIWwpE8QAjSTvkvMR7hTkQwIkoKQYx8iDh2KZfStE1VCJL9bz8BtRUsPA2qytQAAAAASUVORK5CYII=)

### Applications (3)

A lone bright pixel is eroded away

```mathematica
In[39]:= ImageData[Erosion[Image[{{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}], 1]]
Out[39]= {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}
```

A Bit image stays Bit

```mathematica
In[40]:= ImageType[Erosion[Image[{{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}], 1]]
Out[40]= "Bit"
```

A solid field survives: replicate padding

```mathematica
In[41]:= ImageData[Erosion[Image[{{1, 1, 1}, {1, 1, 1}, {1, 1, 1}}], 1]]
Out[41]= {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}}
```

## Implementation notes

**Algorithm.** `builtin_erosion` is flat morphological erosion: the **minimum** over a
neighbourhood. `morph_builtin(res, MORPH_ERODE, false)` reads the structuring element with
`morph_element` — an integer radius `r` means a full `(2r+1)²` rectangle, a matrix means its
nonzero **support** (flat: the element's values do not enter the minimum, which keeps
`Erosion[img, BoxMatrix[1]]` and `Erosion[img, 1]` the same operation). Padding replicates the
edge, the same rule the convolutions use; this is what makes the morphology laws hold at the
border — zero padding would let an erosion see a black neighbour that is not there.

A full rectangle is **separable** for the minimum exactly as for a sum (the min over a
rectangle is the min over rows of the mins over columns), and a 1-D min is further reduced to
three comparisons per pixel independent of radius by **van Herk–Gil–Werman** (prefix/suffix
minima over blocks of width k), which is what makes erosion usable at large radii. The fast
path is bit-exact with the naive `morph_direct`, not approximate, because min is associative
and idempotent. Erosion is dual to Dilation: for a symmetric element `Erosion[f, k] =
1 − Dilation[1 − f, k]` exactly, which holds at the border only because replicate padding is
itself self-dual.

**Data structures.** A decoded unit buffer; the result through `image_build_typed`/`_real`. A
`"Bit"` image stays `"Bit"` (a min of stored values is a stored value), other types become
`"Real"`; either way it is a packed buffer (`make check-image-packing`).

**Complexity / limits.** `O(pixels)` for a full rectangle (van Herk), `O(pixels · |support|)`
for an arbitrary element. Radius ≤ 256 planar, ≤ 64 volumetric.

**Attributes:** `Protected`.

## References

**See also:** [Dilation](../../image-processing/Dilation/), [Opening](../../image-processing/Opening/), [Closing](../../image-processing/Closing/), [Image3D](../../image-processing/Image3D/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`Erosion[image, r]` gives the minimum over a `(2r+1) × (2r+1)` square; `Erosion[image, elem]`
uses the nonzero support of the matrix `elem` as the neighbourhood (flat morphology — the
element's values do not enter the minimum). Padding replicates the border, the same rule the
convolutions use, which is what makes `Erosion <= image` hold at the edges too.

Erosion is dual to Dilation: for a symmetric element `Erosion[f, k] = 1 - Dilation[1 - f, k]`
exactly. A `"Bit"` image gives a `"Bit"` image; other types give `"Real"`. A full rectangle is
separable for the minimum, and a van Herk–Gil–Werman pass makes the cost independent of the
radius.
