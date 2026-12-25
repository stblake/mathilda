# Opening

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Opening[image, r]`**

erodes then dilates with the same element, removing bright features smaller than it while leaving larger ones close to their original size. IDEMPOTENT: Opening\[Opening\[f\]\] equals Opening\[f\], which is the defining property and the reason opening twice is not a sharpening loop. A "Bit" image stays "Bit"; other types give "Real".

## Examples (40)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (6)

```mathematica
In[1]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[2]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];
```

```mathematica
In[3]:= Opening[disk, 1]
Out[3]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3ciw2AIBBEwT1j/y1jFSuQzKvAODlC8DNJVrStxy0AAEAAAAgAAAEAIAAABACAAAAQAADq9p52QWt1H9DNjAkQAAACAEDJtN8Lau9q6jeovGsyAZYgAAIAQAAACAAAAQCgXHgWdPuZz64zIhNgCQIgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIDiGzHfiAkAAAEAIAAABACAAABQzj0Lir8mmgBLkAAAEAC7IJkAAAIAQAAACAAAAQAAQAAACAAAAQCgv/sAoIQVtzrUII4AAAAASUVORK5CYII=)

```mathematica
In[4]:= Opening[disk, 2]
Out[4]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAsUlEQVR42u3d0QnAIBBEwd2Q/ls+m4hIZF4DgsP5JVyTTHSsxxUAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgL7v3X3AzL+/HbU1AZ4gAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQABO19gjZgIACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgALe1APTaBb8C6qyLAAAAAElFTkSuQmCC)

```mathematica
In[5]:= ImageDimensions[Opening[disk, 2]]
Out[5]= {16, 16}
```

```mathematica
In[6]:= Opening[bit, 1]
Out[6]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAm0lEQVR42u3RAQ0AAAjDsIN/zyCDhHQS1koy0VltAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwIcWi54BvzXkqDQAAAAASUVORK5CYII=)

### Scope (19)

```mathematica
In[7]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[8]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[9]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[10]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[11]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[12]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[13]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[14]:= volb = Image3D[Table[N[Boole[x <= 6 && y <= 5]], {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];
```

```mathematica
In[15]:= Opening[chk, 1]
Out[15]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAsklEQVR42u3dwQnAMBADQSmk/5YvNRhCgvFsCRru44+bZKLXmlmb8zLZvwEAAEAAAAgAAAEAIABn1XgLcgEABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAAEAAAAgAAAEAoK+7V/9Ab2s1FwBAAAAIAAABACAAAARgzx7A6Qi8b4+aQgAAAABJRU5ErkJggg==)

```mathematica
In[16]:= Opening[ramp, 1]
Out[16]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAp0lEQVR42u3RsREAIAwDMcMG2X9YWIB0uaPRly6tleTkUVXFPrd37ehrAAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAAAAXAAAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQDNdU0EEiVjUUpgAAAAASUVORK5CYII=)

```mathematica
In[17]:= Opening[noise, 2]
Out[17]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABgklEQVR42u3csYqDQBSF4Zu4oNjp+7+j2IhWbrEQLDas0Ymzxu+vhITB8M89ZA7orW3bOf5gHMfHdV3XsZVpmpKs80n3cw9khQACCAABBIAAApCBr7P/gGEYXvp+3/eP67Ztk6zTNI0JEEHYxC0i5k/veZ7uvnua/VcUhQkQQcgbQalG8h0R8SyORBAIIIAAEEAACCAAoY6ObFX2nkPonnVMgAgKXdBvH6im45BeyASIIBGUPIJU0z+UZWkCRBAIIAAEEAACCECoo+O4atpBTAQhtnZBoZrezZr7NAEi6OIRVFXVfIYHGc5YTYsgEQQCCAABBIAAAhDq6Di0mu66zgSIIMTuLugKL27N1jvZgyJIBOWogq9WTYsgEQQCCAABBIAAAhDq6Di0mjYBIgiRogtSTUfSXsgEiCARNOeugq9cTZsAEXTxg9iaRynX/EOACSAABBAAAtTRoZo2ASII74+g//D693dHxHKdV9dcVuVLlodfEyCCCAABBIAAAkDA9fgGmdydMhH4ExUAAAAASUVORK5CYII=)

```mathematica
In[18]:= Opening[rgb, 1]
Out[18]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAxElEQVR42u3YMQ6AIBBFwZXYs0fm5ngBqGXDvNLKOPnJxidzzFiVESWe9yLvuamFfg0AAAACcG9v+gYWAEAAAAiAK0gWAEAAAAiAK0gWAEAAAAiAK0gWAEAAAAiAK0gWAEAAAAiAK0gWAEAAAAiAK0gWAEAAAAhAqSuo+wYWAEAAAAiAf0GyAAACAEAAXEGyAAACAEAAXEGyAAACAEAAXEGyAAACAEAAXEGyAAACAEAAXEGyAAACAEAAAAgAAAEAIACn9wEzQgQ5f1AuaAAAAABJRU5ErkJggg==)

```mathematica
In[19]:= Opening[byte, 1]
Out[19]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABCUlEQVR42u3dMQoDIRgFYQ0BK7u9g53e/1725gJuERCS1W/KvwoZfEwRSLyua4QJKaXgvu5+xyvgpxBAAAEg4FzeOWeVooJMEAggAASoIPWigkwQCCAABKggdxVkgkAAASBABbmrIBMEAggAASrIXQWZIBBAAAhQQe4qyASBAAJAgApyV0EmCAQQAAJUkLsXYIJAAAEgQAVtWS9egAkCAQSAABWkarwAEwQCCAABKuicqhlj+scjoZTiBZggEEAACFBBG1RNa+2rz3/3fXoBJggEEAACTqugXavGr6NNEAggAASooLUV1Ht/RNWoIBMEAggAAU+voH/7QLXW6T3G6AWAAAJAAAFYxwc5gCRaCCpwiAAAAABJRU5ErkJggg==)

```mathematica
In[20]:= Opening[vol, 1]
Out[20]= -Image-
```

![12x10x8 volume](data:image/png;base64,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)

```mathematica
In[21]:= Opening[volb, 1]
Out[21]= -Image-
```

![12x10x8 volume](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQQAAAEECAYAAADOCEoKAAADTElEQVR42u3csW2DUBSGUWylpIss78AAbMKUDOAdGICe0kpLjVJFSuEkiuLAg/+czp15WJ+ub/GqCgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAgIM4OYJtzfP89vlzXdcXp4IgBEfgEWFAEMIjIAoIggAIA4IgAsKAIAiAMCAIIiAKCIIACAOCIALCgCCIgDAgCAIgCgiCCAgDgiAAwoAgiIAwIAgCIAoIgggIA4IgAsKAIAgAwkB5QRABUWBb5xK+xDAMdzEoI8jegyAUYRzHZRzHxSsRBgRBGIQBQfg+DF6P3Q6CYFowLSAIwiAMCIIwCAOCYL9gv4AgmBZMCwiCMAgDgiAMwoAg2C9gvyAIpgVMC4IgDAiDIAgDwiAI9gvYLwiCaQHTQoCX1Af/iELTNGc/g/XdbrdXpyAIwiAACMI+wiAKIiAImBaq513S2ve9/YwgCIMpoKrEQBCEwV8BBMF+QQAQBNNCzLQgAoJAcBgEAEEID4MIIAjB+wUBQBDCpwURQBDCwyACCEJwGAQAQQjfL4gAghA8LQgAghAeBhFAEILDIAAIQvh+QQSo3KmIS18RBEAQAEEABAEQBEAQAEEABAEQBEAQAEEABAEQBABBAAQBEARAEABBAAQBEARAEABBAAQBEAQgLAht2169ChAEUQBB+DoKwgCCIAwgCMIAgmC/AIJgWgBBEAYQBGEAQbBfAEEwLYAgCAMIgjCAINgvgCCYFkAQhAEEQRgg1Sn54YdhuG/9HaZpuqSef9d1buwSBGFIDoIICIIwBAdBAARBGMKDIAKCIArBQRAAQRCG8CCIgCAIQ3AQBEAQWCEMJQdBBASBlaNQUhAEAEHYOAxbB0EEEISCwrBFEEQAQSg0DGsEQQAQhJ1E4b+CIAIIwg7D8KwgCACCcIAw/CUIIoAgHCwMvwmCACAIB4/CT0EQAQQhKAyPgiACEBqGvu8XJwEAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABwEO/6wz5ImEeYTQAAAABJRU5ErkJggg==)

```mathematica
In[22]:= Opening[disk, 3]
Out[22]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAsUlEQVR42u3d0QnAIBBEwd2Q/ls+m4hIZF4DgsP5JVyTTHSsxxUAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgL7v3X3AzL+/HbU1AZ4gAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQABO19gjZgIACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgALe1APTaBb8C6qyLAAAAAElFTkSuQmCC)

```mathematica
In[23]:= Opening[disk, 4]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAm0lEQVR42u3RAQ0AAAjDsIN/zyCDhHQS1koy0VltAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIwIcWi54BvzXkqDQAAAAASUVORK5CYII=)

```mathematica
In[24]:= ImageChannels[Opening[rgb, 1]]
Out[24]= 3

In[25]:= ImageDimensions[Opening[vol, 2]]
Out[25]= {12, 10, 8}
```

### Applications (4)

```mathematica
In[26]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[27]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[28]:= Binarize[Opening[noise, 1]]
Out[28]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABdUlEQVR42u3dyw4CMQxD0RTx/79cdmg2vEc0aY7XaIRk2TS3pTMiYsYHmvP1x8cYnvOmLkFLxYDFup4VpSrPyfbdJEAFqaCvo/RoVZC5diSAGMAAYgAD6PkgtkrHldUvq6B3uE2G50iACuqtccTRq9DuWVVTEU1LgApSQTPrbtE/V0erOJgEqCCDWNsdMQkgBjCAAcQAq6CkU2IDNC0BKiiwoEynjruhaQlQQSoo7R80OqBpCVBBBrFySHknNC0BDGAAMYABBEf3RNMSoIICC8p6IcauaFoCVBDdEzMf5CrzHTs7oWkJUEEGsaiMlKujaQlgAAOIAQwgOLonmpYAFRRwdIW7o3dF0xKgguDoWfn694poWgJUEJ0yiEHTEqCCiAEMIAbA0dC0o4kqiDY+mrgrmpYAFWRHbO7yZtKKaFoCVFDzQWxXpFwFTUsAAxhADGAAwdE90bQEqKCAo7Oi4GiApiVABTVfBZ31i1/xZcoSQAxYrRuQHCmzDYurtAAAAABJRU5ErkJggg==)

```mathematica
In[29]:= EdgeDetect[Opening[disk, 1]]
Out[29]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA6ElEQVR42u3cwQ2DMAxAURux/8phAg45WLHh/QWK+uTIEmkzIlboWJevAAAAAQAgAAAEAIAAABAAAAIAQAAAqLb71Aev1etFXGaaAEeQAAAQgD+V1feCdred6m2k2/OYAEcQAAEAoOlbULftYsrzmwBHEAABAKD46BuxbtvO7nNWv7kzAY4gAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAAKAbeC3q7VzP9drQJcAQJAAABCL8R80t5E+AIEgAAAmAL8q+JJsARJAAABMAWJBMAQAAACAAAAQAgAAAEAIAAABAAAAJwvgcg2Ce7XwXFrwAAAABJRU5ErkJggg==)

### Properties & Relations (6)

```mathematica
In[30]:= Module[{img = Image[{{0., 0., 0.}, {0., 1., 0.}, {0., 0., 0.}}]}, ImageData[Opening[Opening[img, 1], 1]] === ImageData[Opening[img, 1]]]
Out[30]= True

In[31]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[32]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[33]:= ImageData[Opening[disk, 0]] === ImageData[disk]
Out[33]= True

In[34]:= ImageDimensions[Opening[disk, 3]] === ImageDimensions[disk]
Out[34]= True

In[35]:= Max[Flatten[ImageData[Opening[bit, 1]]]] <= 1.0
Out[35]= True
```

### Neat Examples (2)

```mathematica
In[36]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[37]:= Opening[zone, 2]
Out[37]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAFk0lEQVR42u2dSUujQRCGPycSxX3fwCUaEBRRxIv//+BFRBE9iXHDfd9QUTOHgfZhptvUt2QcJ+97KiRDulvrmarq6u66fD5fjiro7e3N2YVCwdmLi4vOXlhYiJJqf3/f2aenp86+ublx9tPTk3c8uVzO2Y2Njc5ub293dl9fn7OHh4cTj3N5ednZS0tLzi6VSt7xWPQjkr5U+gV8seotH5qbm9NK/SYijuuzvr4uDxCCpPQImp6e1uokENdtY2NDHiAESZ+qLpfLlZNGO1NTU4m/+OjoyNnHx8fe5Ovx8dHZr6+vzn5/f//4C/rx8TdUX/9B1KamJm/EMjAw4OzBwcHE49/c3Iz1+dXVVXmAECT9iaBisVj2uWpWur299f787OzM2Q8PD17UlMvl5BOrq/Oiqbm52dm9vb3ef9vW1pb5OhCtW1tb8gAhSPrlnSwpV+N//+vra2dfXV15UROKXhoaGhJP7Pn52WtzPPf3987u7OysKoKIRH6XPEAIqnEEWXayuBMUEpOj7e1tbxTEpIkRV0dHh9dubW1NPLG7uzsvdkIIOj8/d/bLy4uzx8fHveOnuBMXEj/DHTp5gBCkcnQmInaYdOTzeWd3d3dHvjoM6zNMjoijuCJqmPSx7sR61MXFhXf8nFexWKz4vfPz8/IAIUiqHoIY1dDN+XNip7+/39mjo6POHhsbi3y9OowQskIQe426urq8SR+TwZOTE++89vb2vGMLRUGzs7PyACFIql4UxNoOkxRGO8TO5OSkN8Ehgnp6eqIsajJEB8fT0tISVao1sU5FfHG+FjxaEjR5gBAkBEVxNtCZ1NBVWdthksVoh9iZmJhw9tDQkDdK4e5VXBERxA4jtChQvmYzAG0maFwHRm7yACFIioUgHo4IifUTbqAzeaHLs7bDCIc2sUMXJsosUYQlAuE4KZadWZq+vLyMfDUizp020SQPEIKkWAhiohEZeloY+bCWQgSxpEy8MMlitEPsMPIJRSwWhc5qcfzEDscZKolz1ywUHcXFkTxACKpxBFlchu7GdkHWUriBHtpkZ22HqGHEQuyEope44rFWfi/HY2kM4HwZBYVwJA8QgqSKCOIJ9JAYOUifrw/Xk2iSBwhBkhdBjBAiQ9uh9Pn6cD0taysPEIJqHEGW+21CXcHSn+vD9TStrZZPCKptBFl2nbKqyfy3i4j14XqyXC8PEIIkr/dYTsfTlbhhzV4ay5kstguGuovj3joYEjfcWZ9hGTnU6U2b8+J8eew0dDGIPEAIkioiyNJWR7dij1DoBDrb9rjpH+pSDkVZllpKSMQOd6mIUG6yc5wcP+fF+XLMXB8hSAiSYiHIcpcyWw0PDg4qRg7EFPt/LF3K3F1K0x3NaIfYOTw8jHx3VtPm+Dkvjo1RXJp7luQBQpAOaFQUD1ywbY+tfbR5oMNy/0+oSzmrM2KMdoganoLf2dnxjp/jYeQTuu5MHiAESX/tmCqv3qKb81BDKMliUhPqUq7GSXkiiNjZ3d31jp8b7uzujpsMygOEICkTBDEyoc1IhrUXXnzBRIZte0yU/oX7gjgXJlkjIyOxxrC2tiYPEIKkv3NlGU/Bh25NZDRCBNH9v+rWREY7xA7nZdHKyoo8QAiS7AiyXMoatz2Ptwvymi/et8NIiaVjJnTVuDs6dGc1k6y40Y4l4QrVpuQBQlCkFzT0goZe0BCCpG/4jlgU84ZAi3tW+x2xNJi1RDuR3hETgqQ4CAq9Kc9XQS1nxIiguFe4W3CU5k35NNhhbceCIOJRr6kKQVKUtBxN95mZmUn8BbzCPU2kxIgohCDLmSxLhGPZybKsm46pCkFSJjtiTCIKhYK33pIGL99FrGuxTlUqlRKfcZMHCEFCUCyxlMrWxDRXuH8XcSeLu3tpjtbKA4Sg2tZPAxTl9dQj3OgAAAAASUVORK5CYII=)

### Applications (3)

A lone bright pixel is smaller than the element, so it is removed

```mathematica
In[38]:= ImageData[Opening[Image[{{0, 0, 0}, {0, 1, 0}, {0, 0, 0}}], 1]]
Out[38]= {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}
```

A 2x2 bright blob

```mathematica
In[39]:= blob = Image[{{0, 0, 0, 0}, {0, 1, 1, 0}, {0, 1, 1, 0}, {0, 0, 0, 0}}];
```

Idempotent: opening twice is opening once

```mathematica
In[40]:= ImageData[Opening[blob, 0]] == ImageData[Opening[Opening[blob, 0], 0]]
Out[40]= True
```

## Implementation notes

**Algorithm.** `builtin_opening` is `morph_builtin(res, MORPH_ERODE, true)`: an **erosion
followed by a dilation** with the *same* structuring element. It removes bright features
smaller than the element while leaving larger ones close to their original size. Both passes go
through `morph_run` (the separable van Herk–Gil–Werman min/max, bit-exact with the direct
form); `two_pass` runs the second with the opposite operator (`MORPH_DILATE`).

Using the same element both times is what makes the pair **idempotent**:
`Opening[Opening[f]] = Opening[f]`, the defining property of an opening and the reason opening
twice is not a sharpening loop. A different second element would still smooth but would no
longer be an opening. Opening sits in the morphology ordering
`Erosion ≤ Opening ≤ f ≤ Closing ≤ Dilation` pointwise everywhere — the replicate padding is
what keeps that true at the border.

**Data structures.** A decoded unit buffer plus one scratch buffer for the intermediate
erosion; the result through `image_build_typed`/`_real`. A `"Bit"` image stays `"Bit"` (a
max/min of stored values is a stored value), other types become `"Real"`; either way it is a
packed buffer (`make check-image-packing`).

**Complexity / limits.** `O(pixels)` for a full rectangle (two van Herk passes),
`O(pixels · |support|)` for an arbitrary element. Radius ≤ 256 planar, ≤ 64 volumetric.

**Attributes:** `Protected`.

## References

**See also:** [Image3D](../../image-processing/Image3D/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`Opening[image, r]` erodes then dilates with the same element, removing bright features smaller
than it while leaving larger ones close to their original size.

It is **idempotent**: `Opening[Opening[f]] == Opening[f]`, the defining property of an opening
and the reason opening twice is not a sharpening loop — which is why the same element must be
used for both passes. Opening brackets the image from below in the morphology ordering
`Erosion ≤ Opening ≤ image ≤ Closing ≤ Dilation`. A `"Bit"` image stays `"Bit"`; other types
give `"Real"`.
