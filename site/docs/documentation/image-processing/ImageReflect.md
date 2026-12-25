# ImageReflect

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ImageReflect[image]`**

reflects top to bottom; ImageReflect\[image, side1 -\> side2\] maps one side onto another (opposite sides flip that axis, adjacent sides reflect about a diagonal, so a w x h image becomes h x w); the pixel type is kept. ImageReflect\[image, Left\] or Right reflects left to right, and Top or Bottom is the vertical reflection again -- either name of a pair selects the same axis, since reflecting to the top and reflecting to the bottom are one operation. For an Image3D, Front or Back selects the DEPTH axis, the pair Mathematica uses for volumes; those two DECLINE on a plane, which has no depth axis, rather than being reinterpreted as some other axis and turning a mistake into a wrong picture. A reflection is a pure index permutation, so it interpolates nothing: reflecting twice about the same axis is the identity bit for bit, and reflections about different axes commute exactly.

## Examples (41)

Every input below was run against the current Mathilda build and its output recorded.

### Basic Examples (8)

```mathematica
In[1]:= ImageData[ImageReflect[Image[{{1., 2.}, {3., 4.}}]]]
Out[1]= {{3.0, 4.0}, {1.0, 2.0}}

In[2]:= ImageData[ImageReflect[Image[{{1., 2.}, {3., 4.}}], Left]]
Out[2]= {{2.0, 1.0}, {4.0, 3.0}}

In[3]:= Module[{img = Image[{{1., 2.}, {3., 4.}}]}, ImageReflect[ImageReflect[img]] === img]
Out[3]= True

In[4]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[5]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];
```

```mathematica
In[6]:= ImageReflect[chk]
Out[6]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3asQ2AMAwAwTdi/5XNDGmg4L5GaU64sDy7ux00Myefd/j8796/0qcBAABAAAAIAAABACAA/2qqtdv57n1/gBEEQAAACAAAAQAgAAD0YrfdTu6CjCABACAAAAQAgAAAEIDcBWW3k7sgI0gAAAgAAAEAIAAABCB3QdntuAsyggQAgAAAEAAAAgBAAHIXZHfkLsgIEgAAAgBAAAAIAAAByF2Q9/0BRpAAABAAAAIAQAAACEDugnIXJCMIgAAAEAAAAgBAAADopR6fA2WxoEgxUAAAAABJRU5ErkJggg==)

```mathematica
In[7]:= ImageReflect[disk]
Out[7]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3ciw2AIBBEwT1j/y1jFSuQzKvAODlC8DNJVrStxy0AAEAAAAgAAAEAIAAABACAAAAQAADq9p52QWt1H9DNjAkQAAACAEDJtN8Lau9q6jeovGsyAZYgAAIAQAAACAAAAQCgXHgWdPuZz64zIhNgCQIgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIDiGzHfiAkAAAEAIAAABACAAABQzj0Lir8mmgBLkAAAEAC7IJkAAAIAQAAACAAAAQAAQAAACAAAAQCgv/sAoIQVtzrUII4AAAAASUVORK5CYII=)

```mathematica
In[8]:= ImageDimensions[ImageReflect[chk]]
Out[8]= {16, 16}
```

### Scope (20)

```mathematica
In[9]:= ramp = Image[Table[N[(j - 1)/15], {i, 1, 16}, {j, 1, 16}], "Real"];

In[10]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];

In[11]:= noise = Image[Table[N[Mod[i*37 + j*17, 101]]/101, {i, 1, 32}, {j, 1, 32}], "Real"];

In[12]:= rgb = Image[Table[{N[i/16], N[j/16], 0.5}, {i, 1, 16}, {j, 1, 16}], "Real"];

In[13]:= sky = Image[Table[{N[0.15 + 0.7 (16 - i)/16], N[0.35 + 0.45 (16 - i)/16], N[0.85 - 0.35 (16 - i)/16]}, {i, 1, 16}, {j, 1, 24}], "Real"];

In[14]:= bit = Image[Table[Boole[Mod[i + j, 2] == 0], {i, 1, 8}, {j, 1, 8}]];

In[15]:= byte = Image[Table[Mod[i*13 + j*7, 256], {i, 1, 16}, {j, 1, 16}]];

In[16]:= vol = Image3D[Table[N[Mod[z*7 + y*13 + x*3, 97]]/97, {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];

In[17]:= volb = Image3D[Table[N[Boole[x <= 6 && y <= 5]], {z, 1, 8}, {y, 1, 10}, {x, 1, 12}], "Real"];
```

```mathematica
In[18]:= ImageReflect[ramp]
Out[18]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAApUlEQVR42u3RsREAIAACMXQD9h9WF7DUs8mXlGQkWTnUNvb3+4y+BgAAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAAgAAAEAIAAABACAAAAQAAACAEAAAABwAQAAAgBAAAAIAAABACAAAAQAgAAAEAAAAgBAAAAIAAABACAAAHSnDc/nBLwpGNv4AAAAAElFTkSuQmCC)

```mathematica
In[19]:= ImageReflect[zone]
Out[19]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAIhklEQVR42u3dx4sWTRDH8THnnBWzYkbxIIheRGRB8bgX/0AvHsWDinhQMRxEMSGIOeuac3wP+779foQunEVF33eqTz8fH2d7yq3vVFXXdA/q6+v72vw99u/f/49s9uzZU/TRo0eLfvToUdGTJk0qeuXKlUWvX7++6LVr1xa9bNmyomfPnl29zujRo4seOnRo0YMHD26+N758+VL0p0+fin7z5k3RT58+Lfru3btFX758ueizZ88Wffr06aIvXrxYvc60adOK3rx5c9G9vb1F9/T0FD1hwoR/76vJ8VtH/gf85jF079695Q+7d+8u+tixY0W/e/eu6CVLlhS9cePGquuJoAULFhQ9ceLEKl7EhT/r1atXRX/48KGKGtE0fPjwokeMGFH0uHHjqribN29e0cuXL69ic/Xq1VUUHz9+vOhr164VfeDAgaJfv35dnf/OnTvTAxJBOfpJIHaOHDlS9OfPn4tet25d0Vu3bi16y5YtVbedPn160YMGDSr65cuXRT9+/Ljohw8fFt3X11f08+fPq5GMcxsyZEg1gjLSmDJlSnVuU6dOLXry5MlVTM2ZM6eKrFmzZhV96NChos+dO1e1p0NUpgckgjqOIKMdXdtIZseOHUVv27at6FWrVhU9duzYKmpu3bpV9NWrV6va74gjEWR0FCFo5MiRVQSJnblz5xa9aNGiqvY7oiaKpvx82LBh1SROO48ZMyY9IBGUox9BurbRjtjZvn17FTu62507d4q+dOlSNSrwc5OX+/fvfzfyMVmLEjGTuygimjlzZtELFy4sesWKFUWvWbOm+rk40lbawfHx48eiz5w5U03o0gMSQR1HkG5okhVFO7q5GPGJf+rUqSqCjHwsa1szETVfv36tJnTR8PtPnjypIu727dtF37hxo+ibN282tTK1ZeeoxqV9xI7RoGi9cuVKekAiKEc/USwpW9uJoh2xc+LEieqTXRz5fd1Z1ETRiyVl52DkY0Sk+79//76qnz171tTK3X7uPKOSuEOMazevc+/evaZW70oPSAR1HEGuZFlStrZjkiVexM7Jkyer0c6LFy+q6DA5cqVMbY1l1KhR1fqPdaG3b99WIxDxEiHI8rioEWtNUFK2BmX5WnsaZWmf9IBEUMcRZHJh2VYXtoZjkiWOdCuTDl3VlSnrKtZn7LERR0ZHEYKsHYkakz6Tsigycf7el5GYiLY0PX78+Ko9tfP58+fTAxJBOfoRZE3DeourVNZz1CZZRjtiZ8aMGUXPnz+/WktxBUq3FUEDjYJEkKtsLr5HbZAPHjyo3pf3K3Zss1Tba+T9Gh2lBySCOo4g3dzIx6e/UZCfW+swyTLaETt2R0eL4PbqGFGY7EQIcnVPdDgfoxdrTQ7rVOLL+43ss3Tp0mpSpp21Q3pAIqjjCPLpbz1EF/Ppb1Kjq1rbMcny6S92Fi9eXI0cjFLsn/mmnS8oR1vD0eXFjtdxWLI2oVOboGkH7aPdXNDXPt5vekAiqOMIip74JmLWT1xAF1+6vLUdIxy1bmjypasa+ViHMWF0Id7Ssf/WeTpElqVpF/StEXnvau0TtVkaDZrEpQckgrI1sepuUZeyyLKWIoIsKbd5IULsRJGPyVeEIFHj96MkS+w4z6gkbpQYRUfRyybaWbulBySCOo4gExBdKepS1uWjV0GjRXZrO6LGiEXsDPRN+ah90XqRP9f5tGkM8H6NgiIcqbWzpfX0gERQxxFkMqIr+dQ2ctDNTY50K5/yfh6hxusYvYidNt3Rft/reP2on6fN/KNkMHrTX3tqZ+eZHpAI6jiCLOcaLaj9ThuXb6MjvLRBTZsRXfNnzbkJ9ikasA3zdzAR1G0EtXHJH3G9Ni5pcqf+kRFd82fNeaAojmyYHpAI6jiCTExMQKIVpWgFyrZAExA/N0mJXoLwZ0XRS9Ni10TR4fX9uc6nzfy9TlQG127aUzt/86Z//g4mgrqNIEusrkypdSUXrC2xtnkny3ZBS75R26GjzYqY2IlQYxnZ+URz9r68X+cQbQyi1s7WjtIDEkEdR5DuH+0uqCvZAxO9gW7bnovUUZdy1LcjUgbaFyR2XJkSodHOjc7f+/J+nXO0PZr3q53FWnpAIii7o7+7u6Cthu63E0UOYsr+nzZdykYIP9IdbbQjdtwLyDbCqBXT+3JubVoxtad2/ubFlvwdTARld3RTaR30ZQr3w3GbL1v71L6BHu3/07ToUv5Z74gZ7UQbyV6/fr06f+cjRmxf1D7aTXtqZzGYHpAI6jiCfMobsehKvuvkvjf+W93cruAoyTKpibqUf8Wb8iJI7IhW52+UFSFa+/i5bY1GYh4YlB6QCOo4gnRD310yoXAv5WhTUyMZay9ufBGd7aV7/gn7BXkv1nmMdrSJWrtZp9LOnlOWHpAI6jiC3HbMzSV8292nfLSpqaXgaNdEoxFxofv/rl0TjXbEjlGN245t2LChah/nLOK0szo9IBHUcQS5+arnZOlK4kg3jPZSjvaaFl9GSpaOTeh+xd7R0Z7VJllGO95vdFyj9hFrRjva2VNZ0wMSQR1HkKeC6komZR5Y4/4/TbCXcrSpaZsTNIyO/HygJ2j4/WhTEZM+ox0TK6Od6AQN0XfhwoWiDx8+3NROX80VsURQjuKdRimeChodz+cJEUYLrlhFm5r+n84Ri7Bz8ODBqj29X9GXHpAIytbEprYvdJvj+cSRdSQX00WQm5r+V05TFcUmWRF29u3bV7WnczOhSw9IBHUcQZs2bWpqZ6BbMo2O5zOhiM6Udwt3MWV08SecKS9qTOgsKVvbMcmKzpR3btq5t7c3PSARlKMfQbt27ar+hWegexixWNA97ReKaibWYUSEm5oa7VhGtvQdJWLWoyxlR6/cmtzZGOACenRumrUdkyx/ltjRzj09PekBiaAcTdM0zV/cMLf8uxo5lAAAAABJRU5ErkJggg==)

```mathematica
In[20]:= ImageReflect[noise]
Out[20]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAB+0lEQVR42u3dIayBYQCF4d9NmixqhiTKoiaLoqyJJmq6JsqaKIuaTRPlo9y73cgd9/x23i9J9m32PvOfQOV8Pqv4Pp1O5+dl0W63//z6kfdptVoveZ9Pv89XwbEePgDzqczncz2TzCOpukh59m5lII4CICicoGazqTKRUjbi3n0fCoCgcIIOh4NenfPvbP/zm8a778ODGARxXk7QZDJRWfeZRx5kPp04CoCgcIJqtZqYoH33oQAICidou92KCdpHHAVAUDhBw+FQTNC++1AABIUTdLvdxATtI44CICicoNVqJSZoH3EUAEHhBPV6PTFB++5DARAUTtDpdBITtI84CoCgcIJms5mYoH33oQAICieo0WiICdpHHAVAUDhB+/1eTNA+cikAgsIJGo/HYoL2EUcBEBROULVaFRO0jzgKgKBwgjabjZigffehAAgKJ2gwGIgJ2kccBUBQOEHX61VM0D5yKQCCwglaLpdigvaRSwEQFE5Qt9sVE7SPOAqAoHCCjsejmKD54VYI4pgImk6nYoL2EUcBEBROUL1eFxO0j1wKgKBwgna7nZigfeRSAASFEzQajcQE7SOOAiAonKCiKMQEzT9oQBDHRNB6vRYTtI84CoCgcIL6/b6YoH3kUgAEhRN0uVzEBO0jlwIgKJygxWIhJmgfcRQAQdnnDqJwRMpRTu+dAAAAAElFTkSuQmCC)

```mathematica
In[21]:= ImageReflect[rgb]
Out[21]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAyElEQVR42u3YwQ2AIBBFwcVwh5ItGSqABvCsG+cdPRknP9lYVr9XnOoRKZ63JO/58PwKvRoAAAAE4L/V4RtYAAABACAAriBZAAABACAAriBZAAABACAAriBZAAABACAAriBZAAABACAAriBZAAABACAAriBZAAABACAAqa6g6RtYAAABACAA/gXJAgAIAAABcAXJAgAIAAABcAXJAgAIAAABcAXJAgAIAAABcAXJAgAIAAABcAXJAgAIAAABcAXJAgAIAAAB+HobxukSbAv+KKIAAAAASUVORK5CYII=)

```mathematica
In[22]:= ImageReflect[sky]
Out[22]= -Image-
```

![24x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABACAYAAADlNHIOAAAAp0lEQVR42u3c0QmAIBRG4YrAwOZop0Z3lXrQMQT/74zg4XC5Ju3P2/qGaRyOgAACMI+zls8pKIAAEBA6A+7rdwoKIAAE2AOgAAJAgBkABRAAAmJmgLsgBRAAAuwBUAABIMAeAAUQAAJy3gXZAxRAAAiwB0ABBIAA3wOgAAJAgBkABRAAAtwFQQEEgAB7ABRAAAhYbgb4X5ACCAABuW9D7QEKIAAEpDIAPDAStV/g78QAAAAASUVORK5CYII=)

```mathematica
In[23]:= ImageReflect[bit]
Out[23]= -Image-
```

![8x8 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzUlEQVR42u3aMQ6EMBAEwV7E/79sXkDgxARUxyeS0m1gzVSrjdba+nkzk++/d6VPAwAAgAAAEAAAAgBAAP7V7W3n2+/7BzhBAAQAgAAAEAAAAgBAB5vsgrILcoIEAIAAABAAAAIAQACyC8rbjl2QEyQAAAQAgAAAEAAAApBdkLcduyAnSAAACAAAAQAgAAAEILugvB3ZBTlBAgBAAAAIAAABACAA2QX5vn+AEyQAAAQAgAAAEAAAApBdUHZBcoIACAAAAQAgAAAEAIAO9QC292S1XLLeOgAAAABJRU5ErkJggg==)

```mathematica
In[24]:= ImageReflect[byte]
Out[24]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAA6UlEQVR42u3WIQ6AMBAF0UJI9v6n60HW1YBFFFFBKvaNLIZksj9z9N7vNiEimvf/38+GrRBAAAEgoC5XZk4/jDG2vH/9z2pd7Pr/1XcXYIIIAAEEQAXVrCYXYIIIAAEEQAXVrCYXYIIIAAEEQAXVrCYXYIIIAAEEQAXVrCYXYIIIAAEEQAXVfHcBJogAEEAAVJAKggkiAAQQABWkgmCCCAABBEAFqSCYIAJAAAFQQSoIJogAEEAAVJAKggkiAAQQABWkgmCCCAABBEAFqSCYIAJAAAFQQSoIJogAEEAAVJAKAgEEgAAC8OIBoWeplvg90jMAAAAASUVORK5CYII=)

```mathematica
In[25]:= ImageReflect[vol]
Out[25]= -Image-
```

![12x10x8 volume](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQQAAAEECAYAAADOCEoKAAAb/ElEQVR42u3dW4gj150G8E8qqaVWl9QXdUuamZ14Zjy7y27WOMYMmQys4zwkD0tIjAcSyMM+hSQPuxBCMiYPCYSQhwxJINgPSfBDWIxDLpjQbMAOrGO8sDgxYXHs2RjW14xnRuputVRS6y619kU1Wy2XpKo6p7rPkb4PhHtsd8/pUp1f/c+lSgDDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAzDMAwzLREeAkaF/PjHP37V+ecvfvGL9/GoEARmQQFwC1EgCMyCI0AYCAIzp9ne3n7X/vrOnTs10Z9HGAgCozECbhGBYXNzMwEAV69e/RseaYLAaIqACAw2AuMhCgSBUSTPPPPMGwAQi8Xioj9rHIZJAEwKYSAIzAki4BZRGHq9Xke0fYSBIDAnBIAoDIPBIOb27w8PDxuEgSAwiuTXv/717cPDw6bIz5iEwiQEZMAwGAyO/J2f+cxnzvPdJAhMAACmdEphGPwg4BeGcQTcQhgIAiOAgCgKbgCIzi/YKHgBgDAQBEYyAn5h8FoFBIFhY2PDsL8ulUot0eNAGAjCQuZXv/rVX1w6ZEz05x4eHjZFhgGzUHACMClBYVhbW4sBwCc+8YmzPEMIwkIiMKFT+u7Q2Wz2yPcUi0VpE49eEAgKg42AWwgDQVhIAILAMA6AW4KisL6+fvdnx+NxoarFDYVpCBAGgjBX+fnPf/6m88+GYQjvFLRh8IJAUBicCLhFBIZ2u21EIpG26HEgDARBOwAmJQgMGxsb0q7UbjDMQkAEhXa77TrMEIWBKBAEbREIAoMTgRCu1FEZndKtDZMAmHhS+2hDt9t939/3yU9+8hRBYE4kL7zwwp2xcbHQhN04CrMQEIHBRkD2lRoABoNBQujEntIGNwTcsogwEAQFEID7hFkgGLLZ7BoARKNR4RuGxmGYBICMK3Wn04lNmOMwZMDgFYFFh4EgKIRAUBRsBNwiCsNgMFgSPskmwDAJARkoZDKZI99TLpeFjsOioEAQQspvf/vbm/bXS0tLostrTa8AiMIwabwej8cNGTB4RSAIDOMIuCUoDOl0egUAPvrRj2YIAuMbgfGIotBqtQzRTjkJBT+Tdn7bsLq6euT/393d7UhYKjW8AhAUBRuASZlXGAhCSACIwtBqtQxZndINBr8z937aMI6AW4LCsLKycvdnJxIJod9hHIZZCCwCDATBZ5577rldGbPobjBMQ0AUhbW1tfdNCO7s7HRloOAFgKAwOAFwiwgKtVotCgDJZDIqchzmCQWC4AEAGbPoCGl5bRoMbgi4JQgMpmne/XuTyaTw/IIThlkIiMBgI+AWwkAQfCMQxkYYwzAMCUuEhlcAgqDgBGBKhzJErtSxWKwrehzcYJiGgCgK1Wr1fW3+9Kc/vUkQFgwBPzB4XQMPAsP4xFoikRC6yjlh8IJAUBimdVJRGOr1enRpaUkI2UkwuAEwKTrCsLAg/OY3vymGtRFGZBPMLBi8zKwHRcHZSWOxWE+wQwldqf3CUK/Xoy7zNMKVVzKZjPpBQHcUIkRAzmYY2RthnDAEXV7zAsOsTioCQ71ej4quBEyCwQ0ATJ7A9dUGy7I6MicvdYIhQgCCoeC1k4puhBG9UrvBEOBK3RO5UsvoULFYrOsHAb8wuCEg63dwbvn+7Gc/u0EQjjF/+MMfKpC05i1rI4wXGGatgYvAYAMgOr/g1ga/ndRPp6pWq9Kv1E4YvCAQ9HeYdd+HqjBE5hEAzPFGGK8wTKoCRFEAgFarNZC9EjANAVlXa2cnHQ6HUlc0/N74pSoKkXlGIIyNMCIwyNoI4waD32GAHxgmTaqJAml/v1cEgrRhVkcVgcH+2aLHQSUYtAHhxRdf3AM3whxJs9kcQPL8gt/ltSCdwbKstsz7PESv1F5hmPaz5wWFiA4AhLURRsaa9/iJ4PdK7QeGSZ1UxvJaIpEQWl6b1SHGEZB5A1in04nKOg7jMPgFxg8Mb731luX889e//vUT/9yImG4IjL1ZA9GNMP1+f0kEhU6nMxDdCNNutw9FNsJ0u91BwOU1aVfqTqczcHYILwC4/B59L22wAZB1HHB0knQocvPY+HGYhYBqUQKEL3/5y5VHH310INCh3geDnyt1v99f8lMtuM2si56M7Xb7UHQjjJc2TOuo3W63L3ql7nQ6Q5FzYVIbJiEgA4ZardYZ+3j6ASB2V6kNw61btw6gUWIKffy4AQAiMOzu7g5FxnLTYPC6vNbtdgciG2EsyxIekzrbEPRK7QWGaZ00EokkhsNhR2CpdCjzOMxCwC1BYbhz5462q3cx1RrkBwa3TjqrZPMDQ6vV6od4pe6IlJ6zJr/a7fZQ9L1wg8HPlToSiSRG4/LAT2sSfT/t96LdbveDHodZMOgMgPIgOGFwQ8HrlTrIiSR7I4wThqCbYDqdzkBkac1vp5x0tRY5DtPa4PVBLV6Og8u50pb5qPlerzewUZgnBLQAwVktfPzjHx+GNckzaw1c9Eo9+ucwEoksBV3zdmtDgCcge4YhjCu13YZardYJOjaf1QY3AFw6dT8IDMXi3V3wAxkfnEsQBPLSSy8tAcDly5eFVgMSiYQRdBOMlw4xq5OKoDAaZgxldErRK7XfNrhN2smayfeCwCQYZqHgQGBhopV0QWEIc3ktwJV6SXQjjOjVWvRKPasNYU7YATAcbcDS0lKy2+0GRmG8WlhEBLQFwQnDNBRmzazLWl4TWe+eBIMfYPyOq8NaXkskEoYXBARgMGZsaAqMwt7eXnr0frTAQNux0Hi1cBLLa7I2woh0StErdVAYDg4OWo6vMfr+uMSZfMPnHYzJ0XvS9ooAM0cgOGEwTdM4e/ZsW2R57SQ3wsgcV3c6nb6MWfRZCEz4/l5QGCKRiAEA/X5f6KlVbjAQgAUCwc7NmzfXAeDs2bOVk9wI4wZDyFfqtsxPch5vwywERGCwEcD794EMRB9nd+fOnZSMT5sKO61WK0MQQobBKwphLa91u91BmBthJiHgdxZ92nh91KeF0uv1ek4UJgGAyRvEPMPw7rvvRnU5R1VDQDkQdnZ2rFwutxp2teDn04r8wjBp+Ut0I4wNgxcEBNbcjSl37y2Pjkcr4K7PoehxmASDLgioDICyFYJsFJwwbG1t1URn0Y97I4yzk4perV3aEOT5D8teUIhEIjHJx+EIDLdu3Yrr0LHq9XoSAKLRaIRzCAIoAIBsGNrtdgYAkslk7SQ3wnjoENOu1MlRW4JOnhq9Xs++WiPgMw9cq4VJCMiA4ebNmyYkfrx92ACAk4p6wRAABWkbYVzG9kGu1F5hMEKYX7gLQ6PRaAkOhya2YRwB1asAcJXheGFIp9Obx1wtGLLWvN2OuT0EEFi2nwSDEdaVutFotGQPA+zvLxaLazp0llqtlhr9vlGAy44nllKp1Mjn8ysIbxhhBF3z9oBCLITtu86fMRS9Uk/q1G4IyKo43nvvvYzjMXbKIwDuQ1APBQCQDYNhGCkAGAwGHVkbYfweVz8wuO0LkDFh1+v1+o1Goxl0t+GsNjgB0KUSADcmLTQMiaAoOFcCZN1v72eHoAgMjUajOW3vgAgMuiBgWdaSbqsBBOEYYDAMI+G1Wmg0Gu0wltd6vd6g0Wg0YrFYPKRhQFPWTkO8/9mY93zta1+zRsOAqOoIsPvP4U7FUqnUME0zI7tacINhEgIyxtWNRqOBo2vuvVHHiovO5HtBICgMt27dujshaGNAAAjCSaPQGVULCdkwpFKpbrFYbIVwpW7A22Yc3zAsLy8f+ftWV1dTlmU1RbYgO2FwIsAqQEo7kwRBIxgKhcJyUBScMHS73Y7ALr3eNBTGERjP6upqanTyNQPcKHR6BGQPak8GJsc+7o4ILPrNTWHBUCgUlgHADwzjHyCTTCZToxO3GRQFZ7UwCwERGGwEoP6KQJJVwPzd3HQLAHK53BnZMIRRLUyDwcunSGUymVQQFJaXl6Xt4x8fRhAA+alWq3HDMHgvg0owlEqlTqPRiBUKBSMsGIJ8xmQmk/FULUxDoN/v90cVQyzgzV8F1VcDAKBSqQwdd49GVAYAnFQMBwbZ1UKxWByMOrJUGE6dOlWpVCqBt1aPwxCkCuj3+30vKLz22mvabA5yIqB6FQCuMug7jAgDhvX19b3RSbwZ8H75psh9DdOqBV0Q0AUAy7KWYrFYhMuOJwhDs9lcy+Vym7JhkF0teIWh1Wo1g64meIHh9ddf39Ckc8UBIBqN9rl8SRD8wrA3qhg2ZaKQyWTiW1tbvbBhmIaA6N6DGzdu5HF0/0RPZQC4f4EgSIVBdrWwu7sbB4AwYLh9+3ZK4Go/EYZxBFSvAogAQdCqWggLhmQy+QYAtNvtiyIw3Lhx47QOKwJ2x9JhnO2ct5jneYGF2Zhkw2Ca5hnZMMiuFoLAcOPGjdO8ui7exCVBgPBeAwsA8vn8quxq4Z577ukeFwy6AEAEEMby5ZAghACDTBQAoFwurwBANpttyIah3W5f1AWBarU6jMViSxoAcOgYBkQJwILfyxBGtRAWDKNq4TRPWnkIsAqYAxDK5fIro852vw4wyK4WeMLOJwA6HVMlK4RyufyKTBRsGBqNxnI+n0+pPozgCTu1nYeq39I8amd7bE+IQRAUqxZGMDRlomDDYJrm+WQy+bauAKi83GYjoMExbQNcZdBxGNEcDSNSkh/pfn40J/A2qwACQBBChqHZbP5VLpe7VwcYVEFBo/mAtmEYUQ0QaOmwerFI9zK8KRMFG4Zms7lUKBSSulcLlUqlrcMJ62ynLgCAG5PURQEAZMNQLBbbABAGDABuL3rnIgIEQVsYZKIAAOvr6/8w6hSvLRAAzVgsZmgAQNNRVRlgtL+X4U0AOH/+/P0qVws2DEFQqFQqLR1O2kql0oQeVUCT3X7Odyru7OzczuVyp8MYRly8eDF5nNWCEwDVqwDos9RKBBZt6/LOzs7t0TDitOSJxwEA5PN5IywYiIB0AA5EHj57jO2sEwSNYZCJgmMY0dKhcwGAYRgxHdpJBDQH4dq1aw9cv379v1WHIYxqgR2LABCECSgAQBgwmKZ5r+rDCHYueHkGQ03lKsVxPC1HVRUnCIrBsLOzUx5VC1nZMDQajVg+n+9rBkDNsXIRUxkAjY6phTmIsjvabBgkVwtlGwfJMOhw1arZL9WrAPulOgDOF7jKcHwoPP7447uyYZBdMdgoqFItqN7xdawEqtXqvp/H4xOEkPLwww9bAPDCCy+syoYhnU6fCqNaOAkYqtVqVYflNsuyKjj6zIC4ygCA+xAWB4ZSqVQfdeB0GDB84AMfOBYENKgCKjpVAeDGJL1gkF0thAXD/v5+dmNjo0wAlG3n7qhK4Qe16LwxKaxhRBgw7O/vZwEgKAyWZZV1OGntdqo+zrYRYOZwp+LDDz9sPfvss8VsNnufbBjCqBa8wODsWLoAoEslwCzI1uVyufwqAMiEoVQq1RuNRrJQKKTChoEISG9nSYfPkajVancIQsgwyK4WisViEwDCgMGyrJsadK6d0ZAloToCOpyjqiGgIgh/D+B/VK4WwoRBVQB0qAIIwPxWCFJRcMJgmuY/yoZh3lAgAtIReG9UVSXBOQQhFCAbht3d3bcBYGtr67zsauHixYtpTQG4M1oNSCjesW45/xyNRpOqIwBOKuoDg0wUAKBUKnUAIJ/PJ3RBQIOr6y2dqgBwleHYYXhD5WpBVRgIgPzU6/V3DMNYBrjseGJ58MEHr/zxj3/8rzCGEaZpyt6/0DlJFOr1+k2Vy2oHAn/B/9/LkFQZAID7EJREAQBkw7Czs3MHAHK53Ckdq4V6vX5Tl/fQiYDqVQDAjUkLD4NMFGwYRg9QMRYRAV0AODg4eCMajabA6LsxKQwYwqgWZD1yrV6vv20YhvInbb1ef3M0DEipjgC7/xzuVHzwwQevPPvss/+h+jDC75Ob6/W6Fh8xbwOgQxXA7r4gW5evXbt2PwBcv379FdkwNJvN1Vwut3Ec1QIRWEwEPvKRjxgA8Lvf/Y4gaALDvkwUnDDogMDBwcHrABCNRk3V23rlypW7zwl9/vnnlUeAFYKmMOzs7OyPhhEbWIDYCOgEgA5VAIcMHrK3t5cEgM3NzbZsGMKoFuYVBiIgN5cvXzZ0+1RppSqEMGC4du3a/X/605/eevHFF1fDgCGdThd0BeDKlSvR559//nUdOpbjSUxRHdoJTirKhUF2tfDQQw9ZACAbhjCerMSrqz6dax4Q0GIOIaxhRBgwhPWAVgLAthIEFxhM0zyVyWTuyIYhjGpBBRg0QiAKAIZhKN3Brl69egFHb33fIQg48W2wpwBAJgwPPfSQ9dxzz5U2Nzc/qDMMdsfSCQHVM44AuDFJXRhkVwt7e3s3RsMT6TCYprm+yB2LABAELauFsGAolUqtUbWwvCid69FHH/3rUqmk/LMYHnnkkb8lAXO0McmGYXl5eU82DCFUC75huHr16sWxsWtRVQB0OF8IwOLsVLTLvbdkVwumaV45ThjGEVC5CiAC8pLP5/MEIRwY3oLcDUjvAEAulzsnG4Z8Pr+sCwCPPPLIB3X44JNUKqUNBqogMO/3MkivFsKCoVQqtS5cuKA0Ajq84U4ECMAcgFAsFruFQmFJFxhkVwsEgAgQBBcUACAMGC5dupR7+eWXX1J9GEEEJsd+WE273d5XvJ1nwElF9WG4dOnSZZko2DA0Go1sPp/X6ganXC53t73tdruqOgIaHE+tEdBiDiEMGC5dunQZAGTDUCqViqPysKA6ADpUAQSAIEyF4eLFi4bsaiEsGFRBQRcEtra2zsZisbjq7ex0One/jsfjIAgnmFKpFBldgYeyYfjQhz5U/u53v/uq7tVCLpf7K8czA2IqA6BL53AiAG5MWhwYHnvssftkouCEwTTNc8eBgOpVAAEgCFrB8Nhjj90HACHAUBm1dX1RANCsEtgYYVAHg6jOjbdhkF0t2DiEAUOArDleKmd97KUyAM4XM087FUulUsQ0zdXNzU1LNgwA8Pjjj5dPoFpY0+Twr0OjKoBZoK3Le3t7qwAgG4Zqtfr7tbW1D4c8jCAAkkcsupzftVptSBA0g6Farf4eAMKA4cKFC1mVj+dwOMxqhgAB0B2EUqnUyOfzK7JhCKNaCAMGAkAECIILCqMyekV2tXDmzJkDwqA/Aq1Wy4xEIoYO7XR83eIcgmLVgmVZmwCwurq6JxuGlZWVf9IRgWazaQKA6h3M2bnYzgWdQwijWggLhnK5/GcAyGazf6cDAOxYBEDbSUUbhnQ6vSobBtnVgoowEAHp7cwAQL/f5we14GRvcGoDQKFQSMquFlKpVHleYGg2m+nRvQyG4tVKxvlnVW8WsgEA9yGoC4NMFEY5N/rnO7JhOA4UbAQ0mLPI6FQFgBuT9EFBdrUQFgzlcvnPrVbr1NbW1j0EQN3U6/VkNBqNgNF3Y1LIMEitFnZ3d98FgKAwVKvVw9FQIK34evvd9yIajXZUBoBdf053KhaLxXY6nY7n8/kl1YcRXmGwAYAem26SulQB7O6Y77sdcXRFohvCjz337W9/+59l/1AbhnEE7JfqADhfCrczVa/Xk/ZLYahS9osVQkgoSK4WYKPwjW98499ko1CtVtc1uLqmRkOWqOJYpTSpVlKsEI4ZhjAqhjCqBdWvWiqfvLVaLeV86XJMOYeAmY8z3wWAXC63FUbFYJqm0tUCr1rzVwVUq9UEABiGEeGkonowxPL5fD+MauE73/nOf+oIQLVaHY6GAcp3MMuylhyrFz3VEQBXGdSHoVQqxUbzC1Jh+PznP58FgCeffLKsCwI6AaBDFQCuMhwvDLKrBRuHMGBQEQH7pToC9kvxdiar1WpiHjHQYpVhZ2dnt9lspnO53KpsGADg/PnznXmqFizLShiG0YNG+xdisVhEZQAAbkxSEQZrNIxYlfxkpZXNzc2GzsMIy7IS3MREBBZyH0IYMOzt7a0AQBgwPPHEEy9vbGxcIgBEgCCEDEMY1UIYMOzv7wujYFlWUvWNQQBQqVSGABCPx5OKTwgeuefaMIw+OdB8p6JdLaTT6U3VYdjf338ZALzCoNMVy0YA6q8KxNnlF2DrcliPXNvb21s5ffr0gexqYRIMuiBAAOTm+vXrqwRBExgsy8oCwOrqajkMGCzLuqzJGDsejUb7Ou1hUPhDsJVCYK4/qCXEJzeHAoPKAHAT02IgoBwI29vb9wHApz71qVc1eHLz3MJABOTm+9///jLnEBSEodFoJPL5fEI2DLqjYFnWksqbgtzmLGKx2BIRWLAhw/b29n0yURjB0BlVDAmZKGxsbHx4f3//9zohAE5cEgDd5hDCqBZsGGRXCxsbGx8GABVh0GmMTQQIgmcYPve5z72jcrWgEgwaVQGHOjyJ6Yc//OEKwH0ISuXpp58+FwYMjUYjVigUDNkwHDcKzrsZVZ4XsBFQPYuEgNbLjk8//fQ5mSgAQLFYHACATBjsagHAK4v8bAMCoFe0/nAKGwbTNKeO6UzTTEz5b0dQHEdhZWVl6macVCo19dmNkUjkNgB861vf+ne3//6xj33sX73+vgcHB57eLz8luJ9qwuvGpGq1euizDWH9v1N/tyeeeCJBAuYIBDtf+MIXSrJAGIdBFgh2xmGYBsJ4FeC1Mxw3CG6PjlcVBCKwACDMgiEICHbuvffeoUwQxlEYB2HaUEAlEGZ9foQqIBCABQZhEgoiIGQymRgAbG1t9WSB4IThgQce+BfZnSEsEGq1WleBTj7z//3Rj37EZxsQhMkwyABhEgoiIADA9vb2OVVBqFQqbRx9ZkBURRAIAHhz06z85Cc/yXuZX4C/T1uKT6sW5iHjCKgaIkAQhGD4yle+UiUM+gLw5JNPpthdCYK0/OAHP1iTiYINg2ma8Ww229AMgaajBDeIALNwINgoyK4WAKBcLq8AgKowOAFgJcAQhGOEQRUUdEHgpz/9qcluSBCUguGb3/zmwTxUC9Vq9QAADMOIEQEGXHYMnkkoOJcd4b5sOfXnbm5u/i9CWna0ARiPHxD8zCEEXXYkAARhbmAQBcE0zT4AJJPJt2WAMAkB1UB46qmnMjybCMLcwSALhEkozAKhWq3WHJ035rHjHjsIBIAgLES+973vtWWB4AaDGwhOBMY6r1IgEAGCQBQkgOCEYXt7+9wkAFQD4Wc/+9kazwaCwEyBQQQEAPjFL35h+ei8xw4CEQCXHRn3fPWrX016GUboHiJAEJgFhoEAMBwyQNpdd20dhwy//OUvs3z3GFYIkvOlL30p6QWGkw4BYAjCgsNABBiCsMAwPPPMM3m+AwxBUBSG40CBCDDgpKJeeeqppw5kTioSAYYgzCkMXkDY3t4+w6PHEIQFgGESCESAIQgLiIINAgFgGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGIZhGPXzf9Kr/eo98TY1AAAAAElFTkSuQmCC)

```mathematica
In[26]:= ImageReflect[volb]
Out[26]= -Image-
```

![12x10x8 volume](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAQQAAAEECAYAAADOCEoKAAADsUlEQVR42u3dMW7CQBRF0QGldGuxE+/Eq/ROZhcurbTUiAopBZGiJLbHfud0dDCMrr4+kikFAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACAk7g4gn3d7/fPr6+7ruudCoIQHIF3hAFBCI+AKCAIAiAMCIIICAOCIADCgCCIgCggCAIgDAiCCAgDgiACwoAgCIAoIAgiIAwIggAIA4IgAsKAIAiAKCAIIiAMCIIICAOCIAAIA+0FQQREAUEQA2FAEIRBGBAEYRAGmnV1CRFnDvWzowsp1AiCMAgDgiAMwkCxQ3AJxRkTggtpWkAQhEEYEARhEAaKHYJLWOwXMCG4kAi1IAgDwiAIwoAwFDsElxBxNiG4kAi1IAgDIiAIwoAACIIoIAKCIAwIgCAgDCIgCAiDCCAIoiAACIIwiACCIAwCgCAIgwggCKIgAAiCMIgAgiAMIoAgCIMAIAjxURABBCE4DAKAIISHQQQQhOAwCACIAgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAQpda6OAXY31UUgOaC8IqCMIAgCAMIgjCAINgvgCCYFkAQhAEEQRhAEOwXQBBMCyAIwgCCIAwgCPYLIAimBRAEYQBBEAYQBA9lYWPTND2maXo4iXZ8FE9qKsMw3FyF7SLgFARBGAQAQRAGEUAQThAGURAAQcC0IAKCgDAIAIIgDCKAINgvCACCYFoQAQRBGEQAQRAGAUAQ7BdEAEGInxYEAEEID4MIIAjBYRAABCF8vyACCEL4tCACCEJwGAQAQaDUWpd5nnsnQfFMRUAQAEEABAEQBEAQAEEABAEQBEAQAEEABAEQBEAQAAQBEARAEABBAAQBEARAEABBAAQBEARAEICgIAzDcFvzb9OBA04IwgCC8DYMvhoQBNMCCIIwgCAIAwiC/QIIgmkBBEEYQBCEAQTBfgEEwbQAgiAMIAjCAIJgvwCCYFqAEJfkD19rXfZ+D/M898nfwTiOHtIjCMKQHAQREARRCA6CAAiCMIQHQQQEQRiCgyAAgiAM4UEQAUEQheAgCIAgsHIYWg+CCAgCG4ahxSCIgCCwUxhaCIIAIAiNRGGvIIgAgtBgGLYKggAgCAcIw5pBEAEE4WBh+M8gCACCcPAo/DUIIoAgnCgMvwmCCCAIJw3DT4IgAAhCSBi+C4IIIAiBUXgFQQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAKB9T4nUYmz0OzfqAAAAAElFTkSuQmCC)

```mathematica
In[27]:= ImageChannels[ImageReflect[rgb]]
Out[27]= 3

In[28]:= ImageDimensions[ImageReflect[vol]]
Out[28]= {12, 10, 8}
```

### Applications (4)

```mathematica
In[29]:= disk = Image[Table[N[Boole[(i - 8.5)^2 + (j - 8.5)^2 <= 25]], {i, 1, 16}, {j, 1, 16}], "Real"];

In[30]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[31]:= Binarize[ImageReflect[zone]]
Out[31]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAABh0lEQVR42u3dW5LDIAxEUTk1+9+y5jcfcY0nxojH6QWkAl19S2AQR2ZmfNBxHNFCJz8/tHqO/RVUKgZUp+0dQXeiNyNqeqLpbH4kAII2R1BEJOzU4UgCIAiCsho1rRY+I2Dzv2ORAAiCoOwV1Z6oGQFNV8YrARC0t35mr2qe/s9PV00SAEGqoGwRtxmx07NSOpsfCYAgX8QSdupwJAEQZCEGOzcxcgdHEgBBEGRbuHCMEgBBFmJZEeERzhSNMC4JgCBV0DJncu78n6pKSQIgCILs+RTuEUkABEHQVpXPaBWRBEAQA4gBDCAGMIAYwABiAAOIAQwgBjCAGMAAYgADiAHho3wU36Wa8aS0BEAQfY2gEU4OxwY36CUAgiBoutvlK11flQAGhGuqI8V2xpvymnVAEC3TrGOHRZ+WZRBEXyPIHlHbak0CIEjvaL2j9Y6GIFrpEZ+VcPT0PEgABFmIdYvtbu+ISQAEkddUvaZKDPCmvDflta+HIPrzXFCrWMHO9fmRAAjaW7/1C6SrJ7bqEQAAAABJRU5ErkJggg==)

```mathematica
In[32]:= Dilation[ImageReflect[disk], 1]
Out[32]= -Image-
```

![16x16 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAAzklEQVR42u3dAQqEMAxFwR/x/leOl9A20nkXEBxSShbcStLRti6vAAAAAQAgAAAEAIAAANC67l0P7p61gqoqE+AIEgAAAnBS9dYvYtNuNX+5NZkARxAAAQAgAAAEAIAAAFAG74JO2/l8vSMyAY4gAAIAQAAACAAAAQAgAAAEAIAAABAAAAIAQAAACAAAAQAgAAAEAIAAABAAAIrvBflekAAAEAAAAgBAAAAIAABl3S4o/kHDBDiCBACAALgFyQQAEAAAAgBAAAAIAAABmNgDNvgVt7gWgnMAAAAASUVORK5CYII=)

### Properties & Relations (4)

```mathematica
In[33]:= chk = Image[Table[If[Mod[Quotient[i - 1, 2] + Quotient[j - 1, 2], 2] == 0, 0., 1.], {i, 1, 16}, {j, 1, 16}], "Real"];

In[34]:= ImageDimensions[ImageReflect[chk]] === ImageDimensions[chk]
Out[34]= True

In[35]:= Max[Flatten[ImageData[ImageReflect[chk]]]] <= 1.0
Out[35]= True

In[36]:= Min[Flatten[ImageData[ImageReflect[chk]]]] >= 0.0
Out[36]= True
```

### Neat Examples (2)

```mathematica
In[37]:= zone = Image[Table[N[(1 + Cos[((i - 16)^2 + (j - 16)^2)/40.])/2], {i, 1, 32}, {j, 1, 32}], "Real"];
```

```mathematica
In[38]:= ImageReflect[zone]
Out[38]= -Image-
```

![32x32 result](data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAGAAAABgCAYAAADimHc4AAAIhklEQVR42u3dx4sWTRDH8THnnBWzYkbxIIheRGRB8bgX/0AvHsWDinhQMRxEMSGIOeuac3wP+779foQunEVF33eqTz8fH2d7yq3vVFXXdA/q6+v72vw99u/f/49s9uzZU/TRo0eLfvToUdGTJk0qeuXKlUWvX7++6LVr1xa9bNmyomfPnl29zujRo4seOnRo0YMHD26+N758+VL0p0+fin7z5k3RT58+Lfru3btFX758ueizZ88Wffr06aIvXrxYvc60adOK3rx5c9G9vb1F9/T0FD1hwoR/76vJ8VtH/gf85jF079695Q+7d+8u+tixY0W/e/eu6CVLlhS9cePGquuJoAULFhQ9ceLEKl7EhT/r1atXRX/48KGKGtE0fPjwokeMGFH0uHHjqribN29e0cuXL69ic/Xq1VUUHz9+vOhr164VfeDAgaJfv35dnf/OnTvTAxJBOfpJIHaOHDlS9OfPn4tet25d0Vu3bi16y5YtVbedPn160YMGDSr65cuXRT9+/Ljohw8fFt3X11f08+fPq5GMcxsyZEg1gjLSmDJlSnVuU6dOLXry5MlVTM2ZM6eKrFmzZhV96NChos+dO1e1p0NUpgckgjqOIKMdXdtIZseOHUVv27at6FWrVhU9duzYKmpu3bpV9NWrV6va74gjEWR0FCFo5MiRVQSJnblz5xa9aNGiqvY7oiaKpvx82LBh1SROO48ZMyY9IBGUox9BurbRjtjZvn17FTu62507d4q+dOlSNSrwc5OX+/fvfzfyMVmLEjGTuygimjlzZtELFy4sesWKFUWvWbOm+rk40lbawfHx48eiz5w5U03o0gMSQR1HkG5okhVFO7q5GPGJf+rUqSqCjHwsa1szETVfv36tJnTR8PtPnjypIu727dtF37hxo+ibN282tTK1ZeeoxqV9xI7RoGi9cuVKekAiKEc/USwpW9uJoh2xc+LEieqTXRz5fd1Z1ETRiyVl52DkY0Sk+79//76qnz171tTK3X7uPKOSuEOMazevc+/evaZW70oPSAR1HEGuZFlStrZjkiVexM7Jkyer0c6LFy+q6DA5cqVMbY1l1KhR1fqPdaG3b99WIxDxEiHI8rioEWtNUFK2BmX5WnsaZWmf9IBEUMcRZHJh2VYXtoZjkiWOdCuTDl3VlSnrKtZn7LERR0ZHEYKsHYkakz6Tsigycf7el5GYiLY0PX78+Ko9tfP58+fTAxJBOfoRZE3DeourVNZz1CZZRjtiZ8aMGUXPnz+/WktxBUq3FUEDjYJEkKtsLr5HbZAPHjyo3pf3K3Zss1Tba+T9Gh2lBySCOo4g3dzIx6e/UZCfW+swyTLaETt2R0eL4PbqGFGY7EQIcnVPdDgfoxdrTQ7rVOLL+43ss3Tp0mpSpp21Q3pAIqjjCPLpbz1EF/Ppb1Kjq1rbMcny6S92Fi9eXI0cjFLsn/mmnS8oR1vD0eXFjtdxWLI2oVOboGkH7aPdXNDXPt5vekAiqOMIip74JmLWT1xAF1+6vLUdIxy1bmjypasa+ViHMWF0Id7Ssf/WeTpElqVpF/StEXnvau0TtVkaDZrEpQckgrI1sepuUZeyyLKWIoIsKbd5IULsRJGPyVeEIFHj96MkS+w4z6gkbpQYRUfRyybaWbulBySCOo4gExBdKepS1uWjV0GjRXZrO6LGiEXsDPRN+ah90XqRP9f5tGkM8H6NgiIcqbWzpfX0gERQxxFkMqIr+dQ2ctDNTY50K5/yfh6hxusYvYidNt3Rft/reP2on6fN/KNkMHrTX3tqZ+eZHpAI6jiCLOcaLaj9ThuXb6MjvLRBTZsRXfNnzbkJ9ikasA3zdzAR1G0EtXHJH3G9Ni5pcqf+kRFd82fNeaAojmyYHpAI6jiCTExMQKIVpWgFyrZAExA/N0mJXoLwZ0XRS9Ni10TR4fX9uc6nzfy9TlQG127aUzt/86Z//g4mgrqNIEusrkypdSUXrC2xtnkny3ZBS75R26GjzYqY2IlQYxnZ+URz9r68X+cQbQyi1s7WjtIDEkEdR5DuH+0uqCvZAxO9gW7bnovUUZdy1LcjUgbaFyR2XJkSodHOjc7f+/J+nXO0PZr3q53FWnpAIii7o7+7u6Cthu63E0UOYsr+nzZdykYIP9IdbbQjdtwLyDbCqBXT+3JubVoxtad2/ubFlvwdTARld3RTaR30ZQr3w3GbL1v71L6BHu3/07ToUv5Z74gZ7UQbyV6/fr06f+cjRmxf1D7aTXtqZzGYHpAI6jiCfMobsehKvuvkvjf+W93cruAoyTKpibqUf8Wb8iJI7IhW52+UFSFa+/i5bY1GYh4YlB6QCOo4gnRD310yoXAv5WhTUyMZay9ufBGd7aV7/gn7BXkv1nmMdrSJWrtZp9LOnlOWHpAI6jiC3HbMzSV8292nfLSpqaXgaNdEoxFxofv/rl0TjXbEjlGN245t2LChah/nLOK0szo9IBHUcQS5+arnZOlK4kg3jPZSjvaaFl9GSpaOTeh+xd7R0Z7VJllGO95vdFyj9hFrRjva2VNZ0wMSQR1HkKeC6komZR5Y4/4/TbCXcrSpaZsTNIyO/HygJ2j4/WhTEZM+ox0TK6Od6AQN0XfhwoWiDx8+3NROX80VsURQjuKdRimeChodz+cJEUYLrlhFm5r+n84Ri7Bz8ODBqj29X9GXHpAIytbEprYvdJvj+cSRdSQX00WQm5r+V05TFcUmWRF29u3bV7WnczOhSw9IBHUcQZs2bWpqZ6BbMo2O5zOhiM6Udwt3MWV08SecKS9qTOgsKVvbMcmKzpR3btq5t7c3PSARlKMfQbt27ar+hWegexixWNA97ReKaibWYUSEm5oa7VhGtvQdJWLWoyxlR6/cmtzZGOACenRumrUdkyx/ltjRzj09PekBiaAcTdM0zV/cMLf8uxo5lAAAAABJRU5ErkJggg==)

### Applications (3)

Default: flip top to bottom

```mathematica
In[39]:= ImageData[ImageReflect[Image[{{0., 1.}, {2., 3.}}]]]
Out[39]= {{2.0, 3.0}, {0.0, 1.0}}
```

The Left side flips left to right

```mathematica
In[40]:= ImageData[ImageReflect[Image[{{0., 1.}, {2., 3.}}], Left]]
Out[40]= {{1.0, 0.0}, {3.0, 2.0}}
```

Reflecting twice is the identity, bit for bit

```mathematica
In[41]:= ImageData[ImageReflect[ImageReflect[Image[{{0., 1.}, {2., 3.}}]]]]
Out[41]= {{0.0, 1.0}, {2.0, 3.0}}
```

## Implementation notes

**Algorithm.** `builtin_imagereflect` flips an image about an axis by a **pure index
permutation** — no interpolation, so it is exact and self-inverse. `ImageReflect[image]`
reflects top-to-bottom (the default); a side argument selects the axis via `reflect_side_axis`:
`Top`/`Bottom` the height axis, `Left`/`Right` the width axis. Either name of a pair selects
the same axis, since reflecting "to the top" and "to the bottom" are the same operation. The
destination pixel `(x, y)` reads source `(w−1−x or x, h−1−y or y)` depending on the mode.

For an `Image3D` (`reflect3_run`), `Front`/`Back` additionally name the depth axis — the pair
Mathematica uses for volumes. Those two **decline on a plane**, which has no depth axis:
silently reinterpreting them as another axis would turn a caller's mistake into a wrong
picture.

Because it is a permutation, the algebra is exact: reflecting twice about the same axis is the
identity **bit for bit**, and reflections about different axes commute exactly.

**Data structures.** One decoded unit buffer in; a fresh same-size buffer out, wrapped by
`image_build_real` / `image3d_build_real` as a packed `"Real"` image (every image head returns
a packed buffer — `make check-image-packing`).

**Complexity / limits.** `O(pixels)`, one pass. The only inputs refused are `Front`/`Back` on a
plane and a non-side symbol.

**Attributes:** `Protected`.

## References

**See also:** [Image3D](../../image-processing/Image3D/)

- Source: [`src/imagegeom.c`](https://github.com/stblake/mathilda/blob/main/src/imagegeom.c)
- Specification: [`docs/spec/builtins/image-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/image-processing.md)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_image.c`](https://github.com/stblake/mathilda/blob/main/tests/test_image.c)

## Notes & additional examples

### Notes

`ImageReflect[image]` reflects top-to-bottom; `ImageReflect[image, Left]` (or `Right`) reflects
left-to-right, and `Top`/`Bottom` is the vertical reflection again — either name of a pair
selects the same axis, since reflecting to the top and to the bottom are one operation. For an
`Image3D`, `Front`/`Back` select the depth axis; those two decline on a plane rather than being
reinterpreted.

A reflection is a pure index permutation, so it interpolates nothing: reflecting twice about
the same axis is the identity bit for bit, and reflections about different axes commute
exactly.
