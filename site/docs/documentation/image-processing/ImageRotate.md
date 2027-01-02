# ImageRotate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ImageRotate[image]`**

rotates a quarter turn counterclockwise; ImageRotate\[image, angle\] rotates by angle in radians counterclockwise (use n Degree for degrees; a negative angle turns clockwise); ImageRotate\[image, side\] turns the top of the image to face side (Left, Right, Top or Bottom) and ImageRotate\[image, side1 -\> side2\] turns side1 onto side2. A multiple of a right angle takes an EXACT index-permutation path -- every pixel lands on another pixel's position, nothing is interpolated, and four quarter turns are exactly the identity. An odd number of quarter turns swaps the dimensions. Any other angle interpolates bilinearly, sampling the source per destination pixel (inverse mapping, so every output is filled exactly once; forward mapping leaves holes wherever the rotation stretches). Area rotated in from outside reads as 0 rather than the replicated edge, because that area was never photographed and smearing the border across it would invent content. Unlike Mathematica, a free angle keeps the input's dimensions (Mathematica's size Full) rather than enlarging to enclose the rotated image.

## Examples (46)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (8)

```mathematica
In[1]:= ImageData[ImageRotate[Image[{{1., 2.}, {3., 4.}}]]]
Out[1]= {{2.0, 4.0}, {1.0, 3.0}}

In[2]:= Module[{img = Image[{{1., 2.}, {3., 4.}}]}, Nest[ImageRotate, img, 4] === img]
Out[2]= True

In[3]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[4]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[5]:= ImageRotate[chk]
Out[5]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3asQ2AMAwAwTdi/5XNDGmg4L5GaU64sDy7ux00Myefd/j8796/0qcBAABAAAAIAAABACAA/2qqtdv57n1/gBEEQAAACAAAAQAgAAD0YrfdTu6CjCABACAAAAQAgAAAEIDcBWW3k7sgI0gAAAgAAAEAIAAABCB3QdntuAsyggQAgAAAEAAAAgBAAHIXZHfkLsgIEgAAAgBAAAAIAAAByF2Q9/0BRpAAABAAAAIAQAAACEDugnIXJCMIgAAAEAAAAgBAAADopR6fA2WxoEgxUAAAAABJRU5ErkJggg==)

```mathematica
In[6]:= ImageRotate[disk]
Out[6]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3ciw2AIBBEwT1j/y1jFSuQzKvAODlC8DNJVrStxy0AAEAAAAgAAAEAIAAABACAAAAQAADq9p52QWt1H9DNjAkQAAACAEDJtN8Lau9q6jeovGsyAZYgAAIAQAAACAAAAQCgXHgWdPuZz64zIhNgCQIgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIDiGzHfiAkAAAEAIAAABACAAABQzj0Lir8mmgBLkAAAEAC7IJkAAAIAQAAACAAAAQAAQAAACAAAAQCgv/sAoIQVtzrUII4AAAAASUVORK5CYII=)

```mathematica
In[7]:= ImageDimensions[ImageRotate[chk]]
Out[7]= {16, 16}
```

```mathematica
In[8]:= ImageRotate[chk, 0.4]
Out[8]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAEX0lEQVR42u2dyyu8YRTHn3GJpimlUMiChWQxhZRIEUq55Logl42EhWyIFJKFlYgkkUvZuNS4pBDlUgg1KWVhI5eklEIk5vcPfM/iFHn9fL/Lz8y8vPN1jtN5zvM+NmOMx3yjnE4n5G63G3K73Q75/f296v35+fmQp6enQ35ycgL51NTUd349xstQPyoaQANoAEUD/q58vupCc3NzkBcVFUGelZUF+fr6OuT9/f2Q7+3tQR4REQF5Y2Mj5FtbW5Df3Nyo7quuro4RwBRE0QAaQNGAX1EFdXd3wxeOjo4gd7lckJ+enkKelpYGeWpqKuSDg4OQv76+Qt7W1mY0PaLY2FjIJyYmIB8aGoI8MTER8v39fcgnJycZAUxBFA2gARQNsFQV1N7eDl/Y2NiA/Pb2FvKgoCAV//z8hLy8vBzyj48PyHt6eiBvaGiAvKurS1X1SStiq6urKs4IYAqiaAANoGiA1aog6b+8tjeSkJBgNL2Rx8dHyKenpyHv6OiAvLCwEPKAgADIk5KSII+Li4O8rKxMVd09PDxA7nA4GAFMQRQNoAEUDbBUFSRNBUtzMlJ1tLOzA/nb2xvki4uLkN/d3UHe2dkJeWBgIOR5eXmQLy0tqX4fLy/8N1pfX280K31XV1eMAKYgigbQAIoGWEk2l8sF94hdX1/DD1RVVUEeGhpqND0fqeqQpp2joqIgr6mpgby3txfyvr4+yGtra42mN+Xr6wv5+fk55C8vL4wApiCKBtAAigZYST7SjvLl5WWjmTqW5nDi4+ONpucjVS8pKSmQx8TEQH5xcWE0c002mw3y2dlZVRUkTWtLe9wYAUxBNICiATSA+iHZ7Ha7R7OjfGVlBfL393fIz87OIPd4PKqeTGVlJeStra2Q7+7uQj46Omo0K2vHx8dGM5UtfT85OTmMAKYgigbQAIoGWKoKen5+9mh6PtHR0aoqqKKiAvKRkRHIm5qaIG9paVFVNVIvKDk52WjmiKQpa+k5QtKO+LCwMEYAUxBFA2gARQMsVQWNj4/DKig8PBx+YHt7G3LpuUPSNLJUdeTm5kIeEhIC+djYmNGsfEnXKS0tNZo9ZVKVJe2hk3prjACmIBpA0QAaQP1UFeRwOGAV9PT0ZDQrR9IJFzMzM5D7+flBXlJSYjTPal5YWDBf8VwgqecjTUdL12luboa8urqaEcAURNEAGkDRAEtVQUY4Ryw4ONhodohLVZDUG5FWvqTnAknXKSgogNzf3x/yyMhI1Y74gYEBo3maojQvlJGRwQhgCqJoAA2gaID5DeeIZWdnq6qUw8NDyA8ODoxm57u0417aaS5NHXt7exvNyp1U3UlVkHS/0gkg0tMjGQFMQTSAogE0gDIW6wVJGh4ehnx+ft5odo5L54tJ1cjl5aXRTDtLPzczMxPytbU11X0VFxczApiCKBpAAyga8KeqIK2kHe7SiRWbm5tGc4qr1COSTriQ3u90OiF3u92MAKYgigbQAIoG/I/6B3rMZoBtDi0BAAAAAElFTkSuQmCC)

### Scope (22)

```mathematica
In[9]:= ImageData[ImageRotate[Image[{{1., 2., 3.}, {4., 5., 6.}}]]]
Out[9]= {{3.0, 6.0}, {2.0, 5.0}, {1.0, 4.0}}

In[10]:= ImageData[ImageRotate[Image[{{1., 2., 3.}, {4., 5., 6.}}], -Pi/2]]
Out[10]= {{4.0, 1.0}, {5.0, 2.0}, {6.0, 3.0}}

In[11]:= ImageData[ImageRotate[Image[{{1., 2., 3.}, {4., 5., 6.}}], Right]]
Out[11]= {{4.0, 1.0}, {5.0, 2.0}, {6.0, 3.0}}

In[12]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[13]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[14]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[15]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[16]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[17]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];

In[18]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[19]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];
```

```mathematica
In[20]:= ImageRotate[rgb]
Out[20]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAyUlEQVR42u3YMQ6AIBBFwcXQw5E9MpwALgC1EOeVVsbJTzamOt4Ri2qsO+15ueQ9d8+f0KcBAABAAP5bjuYjWAAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAK4gWQAAAQAgAFddQd1HsAAAAgBAAPwLkgUAEAAAAuAKkgUAEAAAAuAKkgUAEAAAAuAKkgUAEAAAAuAKkgUAEAAAAuAKkgUAEAAAAuAKkgUAEAAAAnB4E7jYEmwu7a28AAAAAElFTkSuQmCC)

```mathematica
In[21]:= ImageRotate[sky]
Out[21]= -Image-
```

![16x24 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAEAAAABgCAYAAACtxXToAAAArklEQVR42u3QMQqAMAwF0CrozT2aq6eJ0E66tg6WjuL7W0hIwpuOfbtSlShrXaYzL2397Jde/30+8ui+sXvR+X9OPw8AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAPhCbihuIRctrQtcAAAAAElFTkSuQmCC)

```mathematica
In[22]:= ImageRotate[bit]
Out[22]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3aMQ6EMBAEwV7E/79sXkDgxARUxyeS0m1gzVSrjdba+nkzk++/d6VPAwAAgAAAEAAAAgBAAP7V7W3n2+/7BzhBAAQAgAAAEAAAAgBAB5vsgrILcoIEAIAAABAAAAIAQACyC8rbjl2QEyQAAAQAgAAAEAAAApBdkLcduyAnSAAACAAAAQAgAAAEILugvB3ZBTlBAgBAAAAIAAABACAA2QX5vn+AEyQAAAQAgAAAEAAAApBdUHZBcoIACAAAAQAgAAAEAIAO9QC292S1XLLeOgAAAABJRU5ErkJggg==)

```mathematica
In[23]:= ImageRotate[byte]
Out[23]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA60lEQVR42u3YMQ6EMAwF0YCQuxw5B3cFFwgdKJH8pmS7HeVr5GOMcbcJvffm+//fz4alEEAAASCgLldmTn+IiFLfV/0PXoAJIgAEEAAVtGcFvd1wVJAJAgEEgAAV5EakgkwQCCAABKggNyIVZIJAAAEgQAW5EakgEwQCCAABKsiNSAWZIBBAAAhQQW5EXoAJAgEEgAAV5EbkBZggAkAAAVBBNevICzBBBIAAAqCCVBBMEAEggACooDrfvQATRAAIIAAqSAXBBBEAAgiAClJBMEEEgAACoIJUEEwQASCAAKggFQQTRAAIIAAf8QD4JF4C3pIKnwAAAABJRU5ErkJggg==)

```mathematica
In[24]:= ImageRotate[zone]
Out[24]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAIhklEQVR42u3dx4sWTRDH8THnnBWzYkbxIIheRGRB8bgX/0AvHsWDinhQMRxEMSGIOeuac3wP+779foQunEVF33eqTz8fH2d7yq3vVFXXdA/q6+v72vw99u/f/49s9uzZU/TRo0eLfvToUdGTJk0qeuXKlUWvX7++6LVr1xa9bNmyomfPnl29zujRo4seOnRo0YMHD26+N758+VL0p0+fin7z5k3RT58+Lfru3btFX758ueizZ88Wffr06aIvXrxYvc60adOK3rx5c9G9vb1F9/T0FD1hwoR/76vJ8VtH/gf85jF079695Q+7d+8u+tixY0W/e/eu6CVLlhS9cePGquuJoAULFhQ9ceLEKl7EhT/r1atXRX/48KGKGtE0fPjwokeMGFH0uHHjqribN29e0cuXL69ic/Xq1VUUHz9+vOhr164VfeDAgaJfv35dnf/OnTvTAxJBOfpJIHaOHDlS9OfPn4tet25d0Vu3bi16y5YtVbedPn160YMGDSr65cuXRT9+/Ljohw8fFt3X11f08+fPq5GMcxsyZEg1gjLSmDJlSnVuU6dOLXry5MlVTM2ZM6eKrFmzZhV96NChos+dO1e1p0NUpgckgjqOIKMdXdtIZseOHUVv27at6FWrVhU9duzYKmpu3bpV9NWrV6va74gjEWR0FCFo5MiRVQSJnblz5xa9aNGiqvY7oiaKpvx82LBh1SROO48ZMyY9IBGUox9BurbRjtjZvn17FTu62507d4q+dOlSNSrwc5OX+/fvfzfyMVmLEjGTuygimjlzZtELFy4sesWKFUWvWbOm+rk40lbawfHx48eiz5w5U03o0gMSQR1HkG5okhVFO7q5GPGJf+rUqSqCjHwsa1szETVfv36tJnTR8PtPnjypIu727dtF37hxo+ibN282tTK1ZeeoxqV9xI7RoGi9cuVKekAiKEc/USwpW9uJoh2xc+LEieqTXRz5fd1Z1ETRiyVl52DkY0Sk+79//76qnz171tTK3X7uPKOSuEOMazevc+/evaZW70oPSAR1HEGuZFlStrZjkiVexM7Jkyer0c6LFy+q6DA5cqVMbY1l1KhR1fqPdaG3b99WIxDxEiHI8rioEWtNUFK2BmX5WnsaZWmf9IBEUMcRZHJh2VYXtoZjkiWOdCuTDl3VlSnrKtZn7LERR0ZHEYKsHYkakz6Tsigycf7el5GYiLY0PX78+Ko9tfP58+fTAxJBOfoRZE3DeourVNZz1CZZRjtiZ8aMGUXPnz+/WktxBUq3FUEDjYJEkKtsLr5HbZAPHjyo3pf3K3Zss1Tba+T9Gh2lBySCOo4g3dzIx6e/UZCfW+swyTLaETt2R0eL4PbqGFGY7EQIcnVPdDgfoxdrTQ7rVOLL+43ss3Tp0mpSpp21Q3pAIqjjCPLpbz1EF/Ppb1Kjq1rbMcny6S92Fi9eXI0cjFLsn/mmnS8oR1vD0eXFjtdxWLI2oVOboGkH7aPdXNDXPt5vekAiqOMIip74JmLWT1xAF1+6vLUdIxy1bmjypasa+ViHMWF0Id7Ssf/WeTpElqVpF/StEXnvau0TtVkaDZrEpQckgrI1sepuUZeyyLKWIoIsKbd5IULsRJGPyVeEIFHj96MkS+w4z6gkbpQYRUfRyybaWbulBySCOo4gExBdKepS1uWjV0GjRXZrO6LGiEXsDPRN+ah90XqRP9f5tGkM8H6NgiIcqbWzpfX0gERQxxFkMqIr+dQ2ctDNTY50K5/yfh6hxusYvYidNt3Rft/reP2on6fN/KNkMHrTX3tqZ+eZHpAI6jiCLOcaLaj9ThuXb6MjvLRBTZsRXfNnzbkJ9ikasA3zdzAR1G0EtXHJH3G9Ni5pcqf+kRFd82fNeaAojmyYHpAI6jiCTExMQKIVpWgFyrZAExA/N0mJXoLwZ0XRS9Ni10TR4fX9uc6nzfy9TlQG127aUzt/86Z//g4mgrqNIEusrkypdSUXrC2xtnkny3ZBS75R26GjzYqY2IlQYxnZ+URz9r68X+cQbQyi1s7WjtIDEkEdR5DuH+0uqCvZAxO9gW7bnovUUZdy1LcjUgbaFyR2XJkSodHOjc7f+/J+nXO0PZr3q53FWnpAIii7o7+7u6Cthu63E0UOYsr+nzZdykYIP9IdbbQjdtwLyDbCqBXT+3JubVoxtad2/ubFlvwdTARld3RTaR30ZQr3w3GbL1v71L6BHu3/07ToUv5Z74gZ7UQbyV6/fr06f+cjRmxf1D7aTXtqZzGYHpAI6jiCfMobsehKvuvkvjf+W93cruAoyTKpibqUf8Wb8iJI7IhW52+UFSFa+/i5bY1GYh4YlB6QCOo4gnRD310yoXAv5WhTUyMZay9ufBGd7aV7/gn7BXkv1nmMdrSJWrtZp9LOnlOWHpAI6jiC3HbMzSV8292nfLSpqaXgaNdEoxFxofv/rl0TjXbEjlGN245t2LChah/nLOK0szo9IBHUcQS5+arnZOlK4kg3jPZSjvaaFl9GSpaOTeh+xd7R0Z7VJllGO95vdFyj9hFrRjva2VNZ0wMSQR1HkKeC6komZR5Y4/4/TbCXcrSpaZsTNIyO/HygJ2j4/WhTEZM+ox0TK6Od6AQN0XfhwoWiDx8+3NROX80VsURQjuKdRimeChodz+cJEUYLrlhFm5r+n84Ri7Bz8ODBqj29X9GXHpAIytbEprYvdJvj+cSRdSQX00WQm5r+V05TFcUmWRF29u3bV7WnczOhSw9IBHUcQZs2bWpqZ6BbMo2O5zOhiM6Udwt3MWV08SecKS9qTOgsKVvbMcmKzpR3btq5t7c3PSARlKMfQbt27ar+hWegexixWNA97ReKaibWYUSEm5oa7VhGtvQdJWLWoyxlR6/cmtzZGOACenRumrUdkyx/ltjRzj09PekBiaAcTdM0zV/cMLf8uxo5lAAAAABJRU5ErkJggg==)

```mathematica
In[25]:= ImageRotate[ramp]
Out[25]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAuUlEQVR42u3WwQkAIAwEwSj232pKOKuQPJwtIcNBVpKUxtpOAACAAADQTKe7XcECAAgAAAHwBckCAAgAAAHwBckCAAgAAAHwBckCAAgAAAHwBckCAAgAAAHwBckCAAgAAAHwBckCAAgAAAHwBckCAAgAAAHwBckCAAgAAAHwBckCAAgAAAHwBckCAABwAgAA5AuyAAEAIAAA5AuyAAEAIAAA5AuyAAEAIAAA9KZVVXEGCwAgAAAE4LsuNvUtDP+rO38AAAAASUVORK5CYII=)

```mathematica
In[26]:= ImageRotate[noise, 0.8]
Out[26]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAKVklEQVR42u2dZ2hVWxCFd2LsPfZeE3vvvfdYoti7+EPwj4oK9oKIBVQM2EGxYEHFnthj7713xd57L/GHMHzCbKKPqA/u7F+Lw8m9+/jerLtmzew5Qc65OPcHV8qUKQVXqVJFcM+ePQU/ePBA8JUrV9R7Jk2apH5OZGSk4HHjxglu0aKF4Lx58wpetmyZ4NDQUMHz588X/OjRI8HPnj37k/88LtjZ+qfL/gP84xXyJz60QYMGapinTZtWcPbs2QVv2rRJcKlSpQRPmDBB8JcvXwTnzJlTcP/+/QUXKFBA8KtXrwQPHz5ccJMmTQSnSJFC/V7uf8iQIYIfP35sEWAUZOv/SUEM4dGjRwteuXKl4KxZswpOnDix4PTp0wvOnz+/qo6+fv0quHDhwoLDwsIEZ86cWfCYMWMEly9fXnCyZMkEDxs2TFVcqVOnFpwrVy7BiRIlUvdmEWAUZOufUBDVSPv27QXv2bNH8KVLlwTnyJFDcL9+/QRXrVpVTcR27typUsSGDRsE37p1S3DdunVVtUNKqVy5sprEkfpIcTVr1hRcvXp1wUOHDhV8+fJliwCjIFt/h4Lo7ZQoUUJNgr59+6aGdoYMGVQV5LuH14nv37+vfu+aNWsEnz17VqWv8ePHq6qGiR6Tu1q1agl++PCh4CxZsgj++PGjSokWAUZBthKEghjmT548UWmBITxx4kQ1/I8cOaImZfycjRs3qteTJEki+NChQ4IrVKgguGzZsoI/fPig7j8oKEjw3bt3BZ84cUJ9du5h69atgosUKSJ41KhRgkeOHCl4//79FgFGQbb+GwUVLFhQ8Lx58wSvXr1acJ48edQEp169eqo/w7+tVKmSqohu374tuE6dOqoyoe/06dMnlQratWsn+MKFC4JXrVql0qOPsohPnz6tqrVUqVI5zXd6+vSpmpBaBBgF2VIpKFOmTIJ79eoleOHChWpY0ScZNGiQ04rgVEcMVV9ixaoZqaZo0aIqLTRr1kzw0aNH1c+nR3T16lU1sSI9kpoOHjwo+Ny5c4IbNWqk0iNVWe/evZ1WlWPiZhFgFBTgFJQ8eXKn9dvQkqXtzIQlPDxcDUnSDi3lNGnSCM6dO7fgxYsXq/SydOlSlS6aNm3qtOpbSEiIWmVjYd1HZcWLF1fpKzg4WL2eMWNG1VPiPbTfmzdvrtKgRYBRUIBTEFVHvnz5nNYDM3v2bFUhrFu3Tk1SeA+9I/76Uykx6eMeaGvHxcWpYX7x4kWnWeVsU2RvEqljwIABqpriGjt2rPpchw8fVtUj97Zlyxb1ufr27WsRYBRk6wcF0W+hKmjVqpXgkydPCn7z5o3gqKgoNTzPnz+vhiHviYmJUf0fKi7aztwnq13Hjx9XP59+1MuXLwWXKVNGcJs2bZzWKklfi8V9qhra5qVLlxZMVcnnYtLKhgSLAKOgAKcg2rn8BWdlJ126dILLlSvntD4Z0hdphOqIn//u3TvBb9++VZWML8GhIuL30gvavHmz4B49eghesGCB4Dt37qgeDr0dn6/FfXIP9LXYfc0GhmLFilkEGAXZ+kFBvt4b0g5//RmeVBT89ec9HTp0ELx9+3bBBw4cUNULLV8mL9wbrWNeZ1Ge9EKKYBWPe2AB3dfuuHfvXvV5SVPLly9X98Yuce7NIsAoKMApiOHJ6g+TiPr16wuOiIgQnDRpUsHVqlUT3LJlS5W+eBSUSoDdy+wdatiwoeD3798LvnHjhuojserEov+LFy8Ez5w5U3C3bt1UJeYryjOhI0WTang/n519TVSeFgFGQQFOQQznJUuWqMokOjpa9V6Y4LDrmDYyD19QgTBseb+vO5rNAPRtKlasKHjfvn3q3/IgBvdPe3zq1Knqs7N6xeO0vIeqj31QpCDujQmsRYBRUIBTEIdasIXPd2iCdjR/8dleyESGnszz58/VJIuVNYYwEyUmcQx/ejs+JTNixAjVw6GvxYMYvuS0UKFCagMAq4e0stkHxeI+92YRYBQU4BTEvhr+ajPEqBBYaTp16pTg9evXqxTBkOfhCCZQJUuWVDf3+vXreGmB4e+7hz1CpLjBgwer9MLEkNUrVtCoHtnvxO89c+aM0/qgfuo7sv8HjYICm4LYJ8Nf5xo1agjetWuX06pUAwcOVGmHbYRz585V76HC2b17t9Ps6xUrVqh7IzWxQN+4cWOnVceuXbvmtOI4C+5cVDJsTmAiuWjRIpVOSXfHjh1TVRZbJS0CjIICnIJ8KmLWrFmqImKFiCqIFEErmD1F/HyqESoK+jOcyUNLnGqKhe979+45zfqmZ7Vjxw6nVcFIj1OmTHFa8wB9Lc4R8jUMkI7478O/tQgwCrKifLxJBK8zeWECQkph8sJDH7R2aV93797daX01vjCnuuB1Jkrcv69niUNZeQ8TMXZf86Q8h7uys5qWNbuyWeljr5RFgFGQFeXV8L9586bTTn/TC2KVin4Oz4tRCbA3hnY0Dzgw+fqpcgQ7l+qldevWaoLDeT6clDh58mQ1KWNHt+/IKp+Fao00SGr6/Pmz09oazQsyCrIlFMRQYnGZvT30W9auXauGJ4+U0nvhPewQ5tk0KigOYvUdF82WLZuqXnxntUhl9LXY10TlxsSNSmnGjBnqc/HoLit3Xbt2dfG1LFoEGAUFOAXR26G6YJiweE164T3sEKZXw5Ckd8Qw5wwftu3R25k2bZrgtm3bOu0kPu+nEuMxWy6qICZxfC72HbGniPewT4mJG5+FvharYxYBRkEBTkH8NefAChboWZT3dQszgeIwDR5kYJLyKz1FvE6lxPC/fv16vEV5znbmdY4443dRZVEZkoq5TyZ3nTp1UimRlj5HwFkEGAUFOAVxXDwTEw4mZdJEP4ThyYoVPRAOzSDdUU0xieM9sbGxKmXR5t22bZu6Z1b6+F0ssnNxiCupmIV+thpyhD4tbnpQrKwxWeOERosAoyCbmqh6Pp07d1ZDm9Y0w5M9M6Qjhh4VCE+m0wqmbcvEh2/o4DvCSDVsLyQ9smJFRUTlRuqjHc298R6ecaPdzT4rqkTSjkWAUZCteGdH07ehZU1Phoc1fHOemdT43lJRu3ZtVUH5RtyzEsfrpD6fr8WWS85zpsriZEXuhyflOcuIZ9D69OkT77xoiwCjIFu/9QYNWqws1tMWZpjT5iXt0HamZU2aYjc1h4EwCZozZ46qcOhZ0duh/cu3e1C58XwZ2xp5Wp/9Qkxgp0+f7rRBHBYBRkG2Evw9YkwoeMiC9jVbB5m8UE1RyTCp4eEIfiY9Fno1vjdc8G8545pDNpg0+VQZT/HzQAopiwmXRYBRkK3fWUHOubiE+CD6IR07dlQVDnuKWJTnfGme1ue73enb0EeiwuE9Xbp0cdqsIZ4dIz3yb5kAcp9UXL+SZFkEGAXZ+mvvlKc64jksvtudtjbVC495speGSoNntZj00Y/yHejg4Qhe9w1x5fg1thcmFO1YBBgF2UpwFeR+4QXQVEcMc98YfPpOnOLIeziPiD1I7E2iwuGoedId34hBq5kVMYsAoyBbCb2+A9DYkeF4Y/RQAAAAAElFTkSuQmCC)

```mathematica
In[27]:= ImageRotate[disk, 1.2]
Out[27]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAB+0lEQVR42u3dMYoiQRSH8ZplERNDz6AY6QG8gl5AxMjMUEMDzUyNzETMjPQIegEjEa9gaCImuxeoGuhl2J52fl/4Z2CgPt6bR3e9no8Qwp+A3PjlCAggAAQQAAIIAAEEgAAC8P/4ndcvrlQq0fzxeETzUqkUzRuNRjQ/n88qAAQQAAIIQJqPkNMbscViEc273W40v16v0bzT6UTz0+kUzbfbbTTfbDbR/Pl8qgAtCAQQAAJMQZ9QLpej+Xg8juaj0SiaV6vVXA5iOp1G8/l8rgK0IBBAAAgwBX3CcDiM5qvVqhAHcb/fo/l6vc40HaXe6KkALQgEEAAC3nUKOh6P0bzdbhf6gG63WzSv1WoqQAsCAQSAgPCTbkc3m823nHZSpO4jpW5rv14vFaAFgQACQEB4x2dBqb/+u90uZLm9XHRarVb4it00FaAFEQACCEAoyLOg1LOOer3+lgeU2jX7qk18FaAFEQACCEBRpqDUd372+300HwwG4TvtgmUltVmvArQgEEAACPhpU1BqB2oymWT6+dlsFr7TLthyuQxZviOkArQgEEAACAh2xMK/fEeo3+9H816vF7Lcvj4cDiHLG7rUM6vUFKcCtCAQQAAIMAXlS2o37XK5hCz3l7L+5w4VoAWBAAJAgCkIKoAAEEAACCAABBAAAggAAQXnL6ghciaKXy62AAAAAElFTkSuQmCC)

```mathematica
In[28]:= ImageRotate[zone, 0.3]
Out[28]= -Image-
```

![32x32 result](data:image/png;base64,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)

```mathematica
In[29]:= ImageChannels[ImageRotate[rgb]]
Out[29]= 3

In[30]:= ImageDimensions[ImageRotate[sky]]
Out[30]= {16, 24}
```

### Applications (4)

```mathematica
In[31]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[32]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[33]:= EdgeDetect[ImageRotate[chk]]
Out[33]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA7klEQVR42u3dQQqDMBBA0Z/S+185vYBZWMQIvr/s0sekMgqOanbQnIc/N8ZI685et49LtjcAAAAIwHv7rv61dc/dkQlwBAEQAADa1FjtgmQCAAgAAAEAIAAABACAAPSaJ2Le/8kTMUeQAAAQgDwRkwkAIAAABCC7IGUX5AgSAAACkF2QTAAAAQAgANkFKbsgR5AAABCA7IJkAgAIAAAByC4ouyAT4AgSAAACkF2QTAAAAQAAwCUAAEAAAAgAAAEAIAAABACAeubXVL0v1F/v/5gAR5AAABCAp90Fre5qfGv+2lbX2QQ4ggAIAABt6gfwCjOx122WgAAAAABJRU5ErkJggg==)

```mathematica
In[34]:= Binarize[ImageRotate[zone, 0.5]]
Out[34]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABoElEQVR42u3dwQrDIBCE4U3p+7+yvfZSaIi6q35zLk1gmJ/RxM0VES2S1Vr6LfzUdV1D//8VlCoGZCdsJoIqoyYLTRIAQRDUKqGmV7Rn4u7JPUsABJ2t98yYj17U3L1WhVYmAQzQgtou2FmxxUkABEFQOxU1FXAkARB0+EKswr7NKtvOIxZuEgBB9oJoEI6+f/ML1xIAQRBUqvmMaBoj7rlXO5IACIKglAjPfBr1TxvJugcJgCAIOuot6BE4etKIJACCIGibVwRXaUff15UACIIg6oiju41IAiCIAcQABtBOLWin46gSwABiAAOIAQwgBjCAGMAAYkDYC4rMc1USQAyAoNj3/FdM3IqXAAiCoFLvyUgAMeAoBM1ERDUcVRg2IgEM0IK2nMOzypFbCYCgMDXxTqyyzlJVbjhPJkxKAARpQWWPdlaeytiruUkABGlBrUfcThjiOqKVSQAEaUHbjAUzvp4gyEd8Fm1HvRZWPuIDQTTta6orfn2j2mxqCYAgC7FtULDiA30JgCAtqJkRlNfQJACCIKid2nC8HU0MyNYHiKunytnbCNsAAAAASUVORK5CYII=)

### Properties & Relations (6)

```mathematica
In[35]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[36]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[37]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[38]:= ImageData[ImageRotate[ImageRotate[ImageRotate[ImageRotate[chk]]]]] === ImageData[chk]
Out[38]= True

In[39]:= ImageChannels[ImageRotate[rgb]] === ImageChannels[rgb]
Out[39]= True

In[40]:= ImageData[ImageRotate[disk, 0.]] === ImageData[disk]
Out[40]= True
```

### Neat Examples (2)

```mathematica
In[41]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[42]:= ImageRotate[zone, 0.7]
Out[42]= -Image-
```

![32x32 result](data:image/png;base64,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)

### Applications (4)

A quarter turn swaps the dimensions: {3,1} -> {1,3}

```mathematica
In[43]:= ImageDimensions[ImageRotate[Image[{{0., 1., 0.}}]]]
Out[43]= {1, 3}
```

A quarter turn counterclockwise, exact

```mathematica
In[44]:= ImageData[ImageRotate[Image[{{0., 1.}, {2., 3.}}]]]
Out[44]= {{1.0, 3.0}, {0.0, 2.0}}
```

An angle in degrees is accepted and numericalised

```mathematica
In[45]:= ImageDimensions[ImageRotate[Image[{{0., 1., 0.}}], 90 Degree]]
Out[45]= {1, 3}
```

A half turn is still an exact permutation

```mathematica
In[46]:= ImageData[ImageRotate[Image[{{0., 1.}, {2., 3.}}], Pi]]
Out[46]= {{3.0, 2.0}, {1.0, 0.0}}
```

## Implementation notes

**Algorithm.** `builtin_imagerotate` rotates counterclockwise (positive angle), defaulting to
a quarter turn. It accepts an angle in radians, an exact form such as `Pi/2` or `90 Degree`
(numericalised through `N` first, since `na_read_scalar` refuses a symbolic value), a side
(`Left`/`Right`/`Top`/`Bottom`, turning the top of the image to face it), or `side1 -> side2`.

The key split is between right angles and everything else. When the angle is a multiple of a
right angle (tested on the *angle*, `|q − round(q)| < 1e-9`), `rot90_run` takes a **pure index
permutation** — every pixel lands on another pixel's exact position, nothing is interpolated,
four quarter turns are exactly the identity, and an odd number of quarters swaps the
dimensions. Any other angle calls `rot_free_run`: a bilinear **inverse** map (iterate over
destination pixels, ask where each came from, so every output is filled exactly once —
forward mapping leaves holes where the rotation stretches). The inverse rotation uses
`[[c, −s], [s, c]]`, the transpose of the textbook y-up matrix, because image rows run *down*.
Area rotated in from outside the frame reads as 0, not the replicated edge, because that area
was never photographed and smearing the border across it would invent content.

**Data structures.** One decoded unit buffer in; a fresh buffer out (dimensions swapped for an
odd quarter turn), wrapped by `image_build_real` as a packed `"Real"` image (every image head
returns a packed buffer — `make check-image-packing`).

**Complexity / limits.** `O(pixels)`. A free angle keeps the input's dimensions (Mathematica's
`Full` would enlarge to enclose the rotated image), so corners rotate out of frame — an
intentional divergence.

**Attributes:** `Protected`.

## References

**See also:** [Automatic](../../expression-information/Automatic/)

- Source: [`src/imagegeom.c`](https://github.com/stblake/mathilda/blob/main/src/imagegeom.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`ImageRotate[image]` turns a quarter counterclockwise; `ImageRotate[image, angle]` turns by
`angle` radians (use `n Degree` for degrees, a negative angle turns clockwise); a side argument
turns the top of the image to face `Left`/`Right`/`Top`/`Bottom`, and `side1 -> side2` turns
one onto the other.

A multiple of a right angle takes an **exact** index-permutation path — nothing is
interpolated, four quarter turns are the identity, and an odd number of quarters swaps the
dimensions. Any other angle interpolates bilinearly, and area rotated in from outside reads as
0 rather than the replicated edge, since it was never photographed. Unlike Mathematica, a free
angle keeps the input's dimensions rather than enlarging to enclose the rotated image.
