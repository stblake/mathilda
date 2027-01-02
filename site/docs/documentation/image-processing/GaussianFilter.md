# GaussianFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GaussianFilter[image, r]`**

blurs image with a Gaussian of radius r. It is exactly ImageConvolve\[image, GaussianMatrix\[r\]\] -- the same matrix through the same convolution, not a second implementation -- and a test asserts the identity.

## Examples (50)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (5)

```mathematica
In[1]:= ImageData[GaussianFilter[Image[{{0., 0., 0.}, {0., 1., 0.}, {0., 0., 0.}}], 1]]
Out[1]= {{0.0113437, 0.0838195, 0.0113437}, {0.0838195, 0.619347, 0.0838195}, {0.0113437, 0.0838195, 0.0113437}}

In[2]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[3]:= GaussianFilter[chk, 2]
Out[3]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABbElEQVR42u3dsW3CQBSA4eeICSxR4IYZ6Og9gDdgNwaht9ywAA0NFJa8grOAr3hNwonvL63TWbpPvkTJSdd0XbfGRufzeetxDMMQmW63W2p83/dVz19an9J6/oT+NQAAAAjA97Yr/XQ+HA6bz5dlSb2gbdvU+Nrnf7/fm8/HcfQF2IIEAIAAfFLN9XpdM78tvF6v1Av2+31q/DzPVc9fWp/SevoCbEEABACAAAAQAAACAEB/WHO5XNbMf4K6rotv+ttOdv7S+pTW0xdgCwIgAAAEAIAAABAAAArngsK5INmCAAgAAAEAIAAABACAwrmgcC5ItiAAAgBAAAAIAAABAKBwLiicC5ItCIAAABAAAAIAQAAAKJwLCueCZAsCIAAABACAAAAQAACKiF3pDvTSraCPxyP1guPxmBr/fD6rnr+0PqX19AXYggAIAAB92p3ypTvQp2lKveB0OqXG3+/3qud3p7wtSAAACEAl/QKDxZ85VeAjAgAAAABJRU5ErkJggg==)

```mathematica
In[4]:= ImageDimensions[GaussianFilter[chk, 2]]
Out[4]= {16, 16}

In[5]:= ImageType[GaussianFilter[chk, 1]]
Out[5]= "Real"
```

### Scope (23)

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
In[16]:= GaussianFilter[disk, 1]
Out[16]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABp0lEQVR42u3d0anCUAyA4Xi9K1QUd3AQcYvO5RbFQdxBWnQGuXeBk4dCa4/0+x+DUI8/CSFN6yYi/gKL8eMnIIAAEEAACCAABBAAAgjA5/hd6sLb7bYYb5pm1Ocz3u93Mf56vUZ9XgYoQSCAABCgC5q2qzkcDsX49Xotxne73ajv83w+i/G2bYvxvu8X6ZpkgBJEAAggAAuxiYn2gvb7fTHedV0xfjweq5oFPR6PYvxyuRTjwzDIACUIBBAAAmJNs6CsG8lmO1m3k3VNMfNsaux1s3NNNSOSAUoQASCAAMSXzIKyLuJ2uxXjp9NpktnO3GTdy/1+L8bP53NMMSOSAUoQASCAAMSXz4KyvZ3aup3aziUDlCACQAABIIAAEEAACCAAUfEsKLtzlD2Tld1B+5Y7Ytm5PCOmBIEAAkBArGwvKOtesv2fbF9o7u3osWT7PNn+T7YvZDtaCQIBBICAWNksKHvfTvYEekZtT8pn5zILUoJAAAEgILwvyFsTZYASBAIIAAEr7oL8g4YMUIJAAAEgQBcEGUAACCAABBAAAggAAQSAgCr5B/CAjBAnBXa9AAAAAElFTkSuQmCC)

```mathematica
In[17]:= GaussianFilter[ramp, 2]
Out[17]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAsklEQVR42u3RoRGAAAwEwYCIikj6LxYaCChmMHvy5e+RmVcsVdU2R3ev+8zYX/55+vMM/RoAAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAAwAUAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAADQN93DtQSqB9inKgAAAABJRU5ErkJggg==)

```mathematica
In[18]:= GaussianFilter[zone, 2]
Out[18]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAIEElEQVR42u3d144USRCF4QYG773wnguQcBIjLuaBeFpAeO+9997sBbu5H9o8mkbLCq0q6irU6q7KjJnzV0Skm3H06NFvoz+v8+fP/2WObty40eyJiYlm79ixo9mHDh1q9sGDB5u9e/fuZq9Zs6bZ8+fPb/bXr1+b/f79+2a/ffu22e/evWv2x48fu7+dOXNms+fMmdN91oIFC5o9b9687m991sOHD5t98eLFZh8/frzZx44da/aVK1ea/fnz566vpqammj05Ofl3G0Z1/dar/gC/+ZoQO0+ePGn2woULm71p06Zm79+/v9n79u1r9rZt25q9ZMmSriSV9osXL5r97Nmz7uevX7/uYiohSLwsWrSo2UuXLm328uXLu5+LLNtvv758+dJtw4wZM5p969atrj/PnTvXRXopoBA0cAQZ7YgdpWe0o+13Fi9e3OwPHz40++7du9PaDx48aPbTp0+7CPKeomDWrFnNnjt3bhdBK1asaPbatWubvX79+q69cuXKrp2iLJ8rXm7evNnsy5cvN/vly5elgEJQXX8pZqIb7Yiaw4cPN3v79u3dqOP58+fdSMAk5dq1a82+fft2sx8/ftyVp8nRp0+fmv3t27duBDJ79uxpo5pVq1Y1e+PGjV2cmkDpE6OmXbt2dTHoJSqvX7/eTe5KAYWggSNIuZlkiaCEnUePHjX70qVLzT579mz3c6MCk5Q3b95MW/P56f+sUCMy+rpz506z79271+2XSBQ7q1ev7vpH7IhQ+yiKSwGFoIEjSNSk2k7CjvWNEydOdBEkdoyUTKxSJKP9Q/0EvIgp605GTT7LmpKJnjUobcvj3t9LHOm3V69edfvuPUsBhaCBI8iRrFTbUT5GNWLn5MmT3aRDOZtAmSj5LG1rU9ZbEoJEjVGHKNAWR6LVSCxhRyQaZS1btqyb0Bn1FYIKQXU1JTmAbs1EOVvbMcLRFjsiS1xYS7EmYxRh6dj2iCxrLynxMYGyxC1qUg3K9tsvseNAf2qnfdTPoq8UUAgaOIKct+Mb35qJJeVU2zHaETsOgjvqtGHDhu7n4khkmQwmBClt2yN20kC8/U2TBOyv97HNjqCtW7eu20fxXgooBA0cQcrQeTtK0vJpqu2YZClPpWeit3Xr1mkRZHSRphSmKY5GNWLQwXoTqFEYybKP2vpB1DjKliK6zZs3lwIKQXV9R5AS9o0vghxAt6bh2zwlIEY7YichSNkmXCQEWcMRg9aUEnb8rQmdWPNz/aB/9JuoscZlpFQKKAQNHEFKzATE6YLWTCzzOpKlxIxk0vQ/bacLig7rLY6O+VyjL0fBjJr8bcLOOKNj+ko/6B/95m+NlERiKaAQNHAEOTqjZCzhmtQoW6UtgoxkxFEqO4sd75NmHScE2Z40XVBMiZGE3zQyqB9S6Vt/+lzbWQooBA0cQSYXRgLafsfERyn5ZrfuIV783CTLaEfspOQrIcjvpNqOzx2nnfbL/qbETb+lKZe2sxRQCBo4gpSGiYZ1Ht/gaW6M6LAuZEKkLV7GmYKY8CKOUtu8v89NbRtn/VeKrNI0yDS/qBRQCKpydDfCMXIw0kiLILRNgrTT98VIshN20nqxZP+qNnvZhrSaPvqw/gcLQcNG0DiSTCgYB19JkkmeyU7YSShI9q9qc0JiwlfyYSmgEDRwBKXExAQkjSiZXJiApEFtbRPAWKodI/lKeEnrxVLimQbf7VdKpmyzftOfKYkrBRSCamriqFeq1fY7YiGNLjlC5KiQn48z8znVdhKCEhId9bNcPE477Zf91Q/Jh2k+0g9brtX/YCFo2AhyNEospJm9SkmZu/wzrclylnIaaRqFkayfnRc0zmQD26btd+yX9zfa0T9psoHt/wFl9T9YCBo2goxARITTBZ3t7OxfkxelmtZkjbM4Qnn+m9nRRjsiZZxdHG2//RJ3IlT/pGmWttnIqhRQCKpy9LRru1z35DZfaW9nZwubpIyzOEJ5/qo1YiJF1LgK3n7Zfu9p5OMiC/2j32y/aHUaZCmgEFRTE7u4SMtL3V0wrUZX/kp+nMURyvO/WCmfdk30c9tv0udeQK7/0j/6TWR5T5e4lgIKQQNHkKvjfWv7lnfrLeWszEWKCxlEStrbx/u4OOJ37RdkZJWw4yau+ke/2TYRd+HChVJAIaiu7whyK3Xf5krJLdyVatrUNO2aKJpSxPK7dk1M0Y4r+vfs2dO19Y/tvH///qi3Zf2pU6dKAYWgur4jyOP5fGtbt0knR4yzqWnaXyjNHfI7v2rv6HT6hrhI0Y6oOXDgQNcP+kfEudXbmTNnKgoqBNX1T1p4KqhyNvFJJ0ck7KSB/p89QUP735ygIWqMrIz0UpIlgpIfRKjbu7mfttgx2SwFFIIGjiDf1CYjytbaiwfWKEOjJms4fsc9c/7v54iJnatXr456Bz2fPn26W4OqzToKQXU1BJm8uE19WlBgsqZsTWSUfxq8/r+cpuo9TbKMdsSOtiNu+mTLli2lgEJQXf88ytDkyKQpjTopSe9jpGHkIwpMfNIuhSZoP3umvAmX0UvaF0jU2F9LykaMJllGO2LHyNATNPbu3VsKKATV9R1BU1NTo97RhJ6B7giXWLB0LL6UW5qq58iXmEpLSo3WUiKWzvZKS199VprL5EhWKimbZBnt6IcjR46MekdGlgIKQQNH0OTkZFfCSlIZmoA4KK+dtj4z8jHZSevF0kr5cS4jpXE2azXqEy8OoKeSsm02yTLaETs7d+4sBRSC6hqNRqPRH1AUzxKswnoxAAAAAElFTkSuQmCC)

```mathematica
In[19]:= GaussianFilter[noise, 3]
Out[19]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAD4UlEQVR42u2d23LiMBBETbgb+Hq+1EBxv+zLRtvUqtdjbIra+MzTxLEnAtIHqS3Jg/V6/Sh+x+l0+k6L7Xab8qqqUn69XlNelmXKl8tlyieTScqPx2O25uVySfliscjWGY/HtXVce7Sm1jkcDinf7XbZOq49o9Gotj232y3l8/k85avVKnv8qyA+GnwAH46RSkmxoKGSeTweWWnrcZWzqzOdThvVGQwGte1RRCgKNNea+ncVm3rcXavvlZ7vXpfWUfShABDUcwSpHFTmX19/PpvZbJby+/2elb8e1zrD4TCb6/kaKlWNSB29VhGhx/V8raP40jifz9k6+tpdHX0fFF/aBhQAgkBQFjXaK9Bw2NFQ6TlpR7DjkOjaE0GQq6+vxeVN62jbUAAIImoHYipzzZ3EIpLU3GGnTR2HCyd/V0fPd5jV41on0ht0PUMUAIJ6jqCItCPf8hFJOsl3hQg3cHM4dfUjA8lIuN6gekQoAAT1HEEqByfPriTZBhGR9mgdN0BzyHI9QM0jPS7XNkWQ5igABNELelnmbSQZ8WEi7XF11P6N9JocBt21rk4R8Luwo0EQIV/Io1oZdiXJyCAogojItc5r6sp3itSJ4AgFgKCeI0h7FBE5t5Fkn61pfV16ox8FgCB6QY2s464k2Qdr2rUTBYAgIiFI5wLpXBrnpWBNx3tc7lpuyoMgIiEo0ht5992iPljTDo8oAAQxNfFlHwZrOl7H9RhRAAjqOYL2+32jBRFdSbIP1rTLmRcEgoikBt2g42nWbqCngTVd/NMHi8y5QgEgiDti2W9n57FgTRdhH8zVYYEGCCISdXRFvMMO1vRrPhi9IBBENFqg4QY1ziPCmo77YE/TEbkjBoKI3EAsMjB5x92iPljT2n7dPBYFgCAQ1Ag7WNNxH8y1QaeAogAQxGYd2V+4/Z/fvcfOT7Km3WatrJQHQUR2gYaTtsMR1vRrPhhTE0EQUWtHN73RjDUdRy4IAkFE7UN8PrWQ4SdZ065XxrwgEERkF2g0HexgTccHgKyUB0FE7QKNNosOsKaLsA/GrokgiMjumqgzpdssQMCa/vtanZrITXkQRCQE6QOIXa/gU3vs/O/WtHsA9NOz2/gfBEFMTax7fnpkB0Un58gAx/WU3Pmufpv2NN2O3tWPDAxRAAgisr0gfbizekTuOexucw/37a/ydyv0VcJ6rebOI2rTHq2j74kbrGnu9gLSOu758igABPUcQfP5PP1QVVV2sKDy1PPLssz2BPRaXQ+liNA6mmsdxaDWdHUi7dFcceHao7jYbrd5jAjuFDs67VPfw81mgwJAEFEURVH8Av+WDC2ZeRb2AAAAAElFTkSuQmCC)

```mathematica
In[20]:= GaussianFilter[rgb, 1]
Out[20]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3dMQ7DIBBFwTWiBsSJubl9AVwDYl6ZKmL0pVWaPL2PN2aVmNc2+7we8j1/3jOFlgYAAAABuLdcvIEFABAAAAJw5RXUvIEFABAAAALgCpIFABAAAALgCpIFABAAAALgCpIFABAAAALgCpIFABAAAALgCpIFABAAAAJw7BVUvYEFABAAAALgtyBZAAABACAAriBZAAABACAAriBZAAABACAAriBZAAABACAAriBZAAABACAAriBZAAABACAA/lNeFgBAAAAIwO59p7wEV2Zw1wYAAAAASUVORK5CYII=)

```mathematica
In[21]:= GaussianFilter[sky, 2]
Out[21]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAAoklEQVR42u3cUQqAIBAAURPz6t2rT89joPhRxxDzzRF2GJY16Cj39QZMIxoBAQRgHqmNZAoKIAAEbLoDnn6aggIIAAHb7oBsCgogAAS4A6AAAkCAOwAKIAAE2AFQAAEgwFsQFEAACPjpDqjNHaAAAkCAOwAKIAAE+B4ABRAAAtwBUAABIMAdAAUQAALsACiAABDgLQgKIAAE+G8oFEAACFicD00CIPqKkEk9AAAAAElFTkSuQmCC)

```mathematica
In[22]:= GaussianFilter[bit, 1]
Out[22]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABEElEQVR42u3dQQ2EMBRF0ddxhAkc4AAH3SCBDQ5wgAJMYGlGw98wIZy7bjpJT+ii+cm067q+KbQsS2V5eu+l9du2PXr/6vl8or8GAAAAAQAgAAAEAIAAvKs2jmPpLWie59IPHMdRWj9N06P3r56PL8AVBEAAAAgAAAEAIAAAdGPtPM/SW9C+73nT2051/+r5+AJcQQAEAIAAABAAAAIAQDEXFHNBcgUBEAAAAgBAAAAIAADFXFDMBckVBEAAAAgAAAEAIAAAFHNBMRckVxAAAQAgAAAEAIAAAFDMBcVckAAAEAAAAgBAAAAIAAAlacMwlN6C1nXNm/4jvrp/9Xx8Aa4gAAIAQAAACAAAAQCgG/sB76JopTMtavwAAAAASUVORK5CYII=)

```mathematica
In[23]:= GaussianFilter[byte, 2]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABlUlEQVR42u3dQWrCUBRG4aRGjaArcP8rceo4gkIcOFBQB4I6NG7gvsKD0jbmO8OfUmwPuZyBtuVyueyKgPF4HM3FdDq1f7NPJpMi5/f5VeBPIYAAAkDAcKlms1mhglSQEwQCCAABw6ug+Xyugn5hV0FOEAggAAT8twpaLBYqSAU5QSCAABCgglSQCnKCQAABIEAFqRcV5ASBAAJAgApSNSrICQIBBIAAFWRXQU4QCCAABKgguwpygkAAASBABRVD+vs/VVWFe1mW4d51nSfACQIBBIAAFdSjqnm9XuF+u93C/Xq9hvvj8fAEOEEggAAQoIJ6VDWn0ync27YN9+12G+6Xy8UT4ASBAAJAgArqUdVsNpusr099/+fz6QlwgkAAASBgUBX0qVVzv9+zXn/q/UKeACeIABBAAPpSQamqSVXQaDTKqojD4RDuu90u3JumCff9fh/ux+PxR6omVXF1XfuMmBMEAggAAR/5P+VzKyhVEefzOdxXq1W4r9frrGpKvRs59XpStZb78/qkvBMEAggAAT3hDXMpiYWgTkJ+AAAAAElFTkSuQmCC)

```mathematica
In[24]:= GaussianFilter[vol, 1]
Out[24]= -Image-
```

![12x10x8 volume](data:image/png;base64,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UahUKmWVECD5VwSWBgGllx3PnDlT5IkCEVG1WrWJiHjC4FULpmnmAAAAAAiKVQseDLyrhbW1tX0iouFwWFkWBIrFopXL5TIKIFABAQu0McmD4ac//Wlf5mohLQyVSqWK158BgXlmoZ78EgVDoRC93yafz08taYfD4VQYVlZWpq6LZzKZXshn3rwo//KXv1yLi0A2m43V68b9fZMJvdi/1791eRYCSSqEJJOKSfYh6LquAYAlBiEKBRYQVldXTSKig4ODdV4g+GF45ZVXhgka5LGCUKlUYs8HHCcITz311AaaNkCIhIEHCFEosIBARPTiiy+uyQpC8JHnSV6IOk8QAADmEGbmRz/6UZ73/EK5XB5MqxYWIaq89wAIoEJgytNPP91nrRCCOTg4WFe9QqhWq7EnT4+zQjhz5oyB5goQhKPAAsJkHqDjuu5tKoHgf+R5knJ93iAAAQwZhOaHP/xhflq1kFpVTfuUiGgaDHjnAcVdSgYCAGFxYJAFBVUQ+PnPf15EM8SQQar87ne/O2IZMoT9ugfDPIcM3mPPk7z45DiGDEAAFYLU+f73v1+chgLLMIKISrTk7z0AAKgQFqZaSFsheNnd3W0REW1ubt7Do0KIg4AMFcIvf/nLMq4mgLBwMPACIQqFWSCUy+V1HwhxG+7cQQAAAGEp8sc//nGHFwhhMISB4EcgUCFIBQIQAAhAgQMIfhhefPHFtSgAZAPh7NmzBVwNAAGZAgMLCERE77///n8mmEOYOwhAgLDKgITnO9/5zmacYYTqAQIAAVliGAAAgiEDpzz77LPvqDhk+PWvf40twghAmDcMsoAAABCAIAEMxwkCEEAAgmQwzBOEZ555Zh1nHgEIEqMgGgQggAAExfKzn/3sf3mCAAQQgLCgMMQB4be//S0AQADCMsAQBQIQQADCEqLggQAAEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEARBEET+/B/LLxBoApdJ2gAAAABJRU5ErkJggg==)

```mathematica
In[25]:= ImageChannels[GaussianFilter[rgb, 2]]
Out[25]= 3

In[26]:= ImageDimensions[GaussianFilter[vol, 1]]
Out[26]= {12, 10, 8}
```

```mathematica
In[27]:= GaussianFilter[chk, {1, 3}]
Out[27]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABIUlEQVR42u3awYmDUBSG0d9h2hAbsYu7skI32oWNiIUkDTwXDwYE53xLYwx48CLkDkk+aVRVrcNZliU9revadf5br393P3+iRwMAAIAA/N+Gqmq+BY3j2PzCNE1dP3CeZ9f5b73+3f30BBhBAAQAgJ56C9q2rfkWdF2Xt5o/vP7d/fQEGEEABACAAAAQAAACAEDxj1j8IyYjCIAAABAAAAIAQAAAKPaCYi9IRhAAAQAgAAAEAIAAAFDsBcVekIwgAAIAQAAACAAAAQCg2AuKvSAZQQAEAIAAABAAAAIAQLEXFHtBRpAAABAAAAIAQAAACEDsBdkLshdkBAkAAAF4d79V1fxg3/fm8eM4un5gnueu8996/bv76QkwggAIAAA91Bcyf531t0w5QQAAAABJRU5ErkJggg==)

```mathematica
In[28]:= GaussianFilter[chk, 4]
Out[28]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABiElEQVR42u3dQY7CMAxAUbe0G1jRi/X+l+iODaiUC8QjZVREKO8vLVRBvmysEJxunuctCkzTVArH9Xotxs/nczF+Op2ihq7rql6/bdtbn5+9/+zzZuuTrWcf+CgEEEAACPhdhuzb+XK5FOPjOO7SXXwLWZf1eDyK8dvtJgOUIBBAAAj4ii4o27vIup0s3vfHdPl8Pnfpgu73uwxQgkAAASCgqS4o+2Un29s5ardTy7quscfekdVUgggAAQTgU11Q7bkdxL/2jmSAEgQCCAABBIAAAkAAASCgAYbWTjW/+z9ftc+XAUoQCCAABBAAAggAAQSAgAMxtLY30tq8IBmgBIEAAkAAASCAABBAAAgI54LCuSAZoASBAAJAAAEggAAQQAAIiMPMC8r2TGrn4YR5QX+upwxQgggAAQSgtdnR2azjLJ7NUo4fmx1du24yQAkiAAQQgNbuEcvuw8riR9072usesSwuA5QgAkAAAWjtTvmM7FbQrCsId8pHRMSyLDJACQIBBICAlngBukSBPcB9NC0AAAAASUVORK5CYII=)

### Applications (6)

```mathematica
In[29]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[30]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[31]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[32]:= Binarize[GaussianFilter[noise, 2]]
Out[32]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAB00lEQVR42u3dzW6DMBBFYVP1/V/ZWRVl0QhDxniMv7tOXKLqHo0Pf1uttZaDbNt29JHSsMxy67R896fI0PgHDM5v5nq25Ow6UccTtY4GQNDa2WoQC94rGYWXsB+ZDDsaAEGyt6qUUp8yUZyd4lr+VtQ6GgBBcoigOyvZo9pn1/y0/p3raAAEFS6oZ7WzYecbJPZwXxoAQaag2lMFZ9PavTd9NmIQJCFT0KhK9jieOxW3BkCQhG/EMmzWeqvpFmz2WEcDIMhGrI5WyiuraQ2AIFNQqmlnBTWtARAkO4JWuyEim5rWAAgyBXVVytS0BkCQNCJo1CZrZTWtARBU6OhMSnkFNa0BECQhJ+Wp6WvH8/55DYAgCEp7tmgFNa0BEOSM2BQ3MjxVTWsABBUuaKVHhGXzVxoAQRAUfpsqNa0BECQXNmLf1IqavnY8GgBBdPQUNzI8SU1rAATJvwiipu9X0xoAQRA03TN2Zr9qWgMgSA7foJFNKT9JTTsjBkGyT0FRkwk17VWGECQ3bMSo6VjvpAEQBEHD3466sprWAAhyXdDUj3+fXU1rAAQVV0fPppSfpKY1AIKcEavRk0mPDdSMGPQGDQiSrtcFza6mR62jARAkf3kBsgGt78GrzQ0AAAAASUVORK5CYII=)

```mathematica
In[33]:= EdgeDetect[GaussianFilter[zone, 2]]
Out[33]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABuklEQVR42u3dy47EIAxEUWfU///L9GrUsxikpAlgwql9IIlVV2DzOCKixJcq5fPocRzxdLV8b+3Zn6CpEoDJerXYcGfdhSMOgKC9dZwZBdWw0zLyyYCyHu9/tU0OgCAIKj0t1gNfPUYys76RAyAIgspO2MmGIw6AoM0RVCqeOWO9M5OpFdPUd33XGRxxAAQZBamIDU5BcwAEUaxQEWvpqzcSr+LIRAyCKFVFLCZV3LK9MwdAEASVUROuWbmj3v22/B8OgCATsSl5npG5o1pfd00q/7Z/9b9xAARBUGTN58QiqWYOgCBKi6DMBfra6IUDIIiWRtCKxfqWyVRLOxwAQQJAAiAAJAACQAIgACQAAkACIAAkACEdHZNTu7FgUd66IAiitEX5bDjKsGaJAwQAguLpa28yr1niAAiCoCmTqZHHmvVGnz1iEER2yoed8gRBGxxZtsroZeT7tPTFARBkIpY2t5O5gubURAiiWxC085H1vXNHzo6GIHKDhhs0CILcI+YeMQ6AIFruNtUV21cRgyBSEUteEXOnPARR16sMn3SnWA/sSEdDEP3q1VJkX2XzRYZCvHQ0BNF/egNUjx3SxQXGwQAAAABJRU5ErkJggg==)

```mathematica
In[34]:= ImageDimensions[GaussianFilter[Import[Export["/tmp/mathilda_ex.png", rgb]], 2]]
Out[34]= {16, 16}
```

### Properties & Relations (10)

```mathematica
In[35]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[36]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[37]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[38]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[39]:= ImageDimensions[GaussianFilter[chk, 3]] === ImageDimensions[chk]
Out[39]= True

In[40]:= ImageChannels[GaussianFilter[rgb, 2]] === ImageChannels[rgb]
Out[40]= True

In[41]:= ImageData[GaussianFilter[ramp, 0]] === ImageData[ramp]
Out[41]= True

In[42]:= Max[Flatten[ImageData[GaussianFilter[chk, 2]]]] <= 1.0
Out[42]= True

In[43]:= Min[Flatten[ImageData[GaussianFilter[chk, 2]]]] >= 0.0
Out[43]= True

In[44]:= ImageDimensions[GaussianFilter[vol, 2]] === ImageDimensions[vol]
Out[44]= True
```

### Neat Examples (3)

```mathematica
In[45]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[46]:= GaussianFilter[zone, 4]
Out[46]= -Image-
```

![32x32 result](data:image/png;base64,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)

```mathematica
In[47]:= GaussianFilter[zone, 1]
Out[47]= -Image-
```

![32x32 result](data:image/png;base64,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)

### Applications (3)

A point spreads into the kernel

```mathematica
In[48]:= GaussianFilter[Image[{{0., 0., 0.}, {0., 1., 0.}, {0., 0., 0.}}], 1]
Out[48]= -Image-
```

![3x3 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAEgAAABICAYAAABV7bNHAAAAlElEQVR42u3bMRXAMAhAwaRUQcxGA2axkEroxNLeF8BwD6a8zIg4o7G1Vuf4UVWt868hQIAAAQIECBAgAQIECBAgQIAACRAgQIAAAfpAd/e7VWa2zt972yAnBggQIEACBAgQIECAAAESIECAAAECBAiQAL01/RezQYAAAQIECBAgAQIECBAgQIAACRAgQIAAAQL0gx5s1AvX/3d4swAAAABJRU5ErkJggg==)

The centre keeps most of its weight

```mathematica
In[49]:= Part[ImageData[GaussianFilter[Image[{{0., 0., 0.}, {0., 1., 0.}, {0., 0., 0.}}], 1]], 2, 2]
Out[49]= 0.619347
```

A constant-sum kernel preserves overall brightness

```mathematica
In[50]:= GaussianFilter[Image[{{0.3, 0.9}, {0.9, 0.3}}], 1]
Out[50]= -Image-
```

![2x2 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAADAAAAAwCAYAAABXAvmHAAAAWUlEQVR42u3YUQ3AQAgFQa5CEYAs1OCqVUHaJrMCSCbvj1NVdyyWmZvn44qfBwAAAAAAAAAAAAAAAAAAAPBOZ2ZW/0LdbQEAAAAAAAAAAAAAAAAAAACA7/UAVu8I85TBGFQAAAAASUVORK5CYII=)

## Implementation notes

**Algorithm.** `builtin_gaussianfilter` blurs an image with a Gaussian of radius `r`. It is
defined as exactly `ImageConvolve[image, GaussianMatrix[r]]` and **implemented** that way —
`builtin_gaussianmatrix` builds the `(2r+1) × (2r+1)` matrix (`exp(−(dx²+dy²)/(2σ²))`, σ = r/2
by default, normalised by the *realised* sum rather than the analytic `2πσ²` so a truncated
kernel still sums to 1 and does not darken the image), and the same `convolve_dispatch` every
filter uses runs it. Two independent implementations of one identity is how the identity
quietly stops holding, so there is only one. A volume takes `gauss3_kernel` + `convolve3_run`.

The convolution is true convolution (kernel reflected), with replicate ("Fixed") padding — a
constant image convolved with a kernel summing to 1 comes back unchanged everywhere, edges
included, where zero padding would darken them. The Gaussian is symmetric, so reflection is
invisible here; it matters only on asymmetric kernels. The result is always `"Real"` — a
Gaussian of bytes is not a byte.

**Data structures.** A decoded unit buffer and a dense kernel matrix; the result through
`image_build_real` as a packed `"Real"` image (every image head returns a packed buffer —
`make check-image-packing`). `convolve_dispatch` re-derives the kernel's separability, so a
rank-1 Gaussian costs `kw + kh` taps per pixel, not `kw · kh`.

**Complexity / limits.** `O(pixels · (kw + kh))` via the separable path. The radius must be a
non-negative integer (≤ 512 planar, ≤ 32 volumetric).

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/imagefilter.c`](https://github.com/stblake/mathilda/blob/main/src/imagefilter.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`GaussianFilter[image, r]` blurs with a Gaussian of radius `r`. It is exactly
`ImageConvolve[image, GaussianMatrix[r]]` — the same matrix through the same convolution, not a
second implementation — and a test asserts the identity.

The kernel is normalised by its realised sum (not the analytic `2 π σ²`), so a truncated kernel
still sums to 1 and does not darken the image on each pass. Padding replicates the border, so a
constant image comes back unchanged everywhere including the edges. The result is a `"Real"`
image, since a Gaussian of bytes is not a byte.
