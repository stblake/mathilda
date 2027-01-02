# Saving expressions and definitions: MX files

Some results take minutes to compute, and some packages take seconds to load.
Mathilda's **MX** format saves either one in binary form, so that a later
session starts where this one stopped. It is for Mathilda's own data: any
expression, and the definitions of any symbol. To exchange arrays with other
programs, use the formats of [Scientific data I/O](19-scientific-data-io.md)
instead.

| To save | Write with | Read with |
|---|---|---|
| a value | `Export["f.mx", expr]` | `Import["f.mx"]` |
| definitions: functions, variables, a package | `DumpSave["f.mx", ...]` | `Get["f.mx"]` |
| a value, as bytes in memory | `BinarySerialize[expr]` | `BinaryDeserialize[bytes]` |

Every transcript below was produced by the Mathilda binary.

## 1. Saving a value

`Export` chooses the format from the extension `.mx` and returns the file name:

```mathematica
In[1]:= Export["/tmp/tut20.mx", {x^2 + Sin[y]/3, <|"n" -> 12, "label" -> "run 7"|>, 2^100}]
Out[1]= "/tmp/tut20.mx"

In[2]:= Import["/tmp/tut20.mx"]
Out[2]= {x^2 + 1/3 Sin[y], <|"n" -> 12, "label" -> "run 7"|>, 1267650600228229401496703205376}
```

To use another extension, name the format as the third argument of `Export` and
the second of `Import`:

```mathematica
In[3]:= Export["/tmp/tut20.dat", a + b, "MX"]
Out[3]= "/tmp/tut20.dat"

In[4]:= Import["/tmp/tut20.dat", "MX"]
Out[4]= a + b
```

## 2. What is kept

The value comes back exactly: every bit of every number, at any precision.

```mathematica
In[5]:= v = {N[Pi, 50], 1/3, 0.1, 10^40 + 1};

In[6]:= Export["/tmp/tut20.mx", v];

In[7]:= Import["/tmp/tut20.mx"] === v
Out[7]= True

In[8]:= Precision[Import["/tmp/tut20.mx"][[1]]] == Precision[v[[1]]]
Out[8]= True
```

So does its representation. A packed array is written from its buffer and read
back into one, so it is still packed:

```mathematica
In[9]:= r = N[Range[10^6]];

In[10]:= Export["/tmp/tut20_r.mx", r];

In[11]:= {PackedArrayQ[Import["/tmp/tut20_r.mx"]], Import["/tmp/tut20_r.mx"] === r}
Out[11]= {True, True}

In[12]:= FileSize["/tmp/tut20_r.mx"]
Out[12]= 8000119
```

That is eight bytes per number, and about a hundred more for the file.

A subexpression that occurs many times is stored once. Here each step doubles
the expression, which would be about two million leaves written out as text:

```mathematica
In[13]:= e = z; Do[e = h[e, e], {20}]; LeafCount[e]
Out[13]= 2097151

In[14]:= Export["/tmp/tut20_e.mx", e];

In[15]:= FileSize["/tmp/tut20_e.mx"]
Out[15]= 204

In[16]:= Import["/tmp/tut20_e.mx"] === e
Out[16]= True
```

Objects that have no readable text form survive as well. A `LinkedList` comes
back as a new list with the same elements, and a `CompiledFunction` is compiled
again when it is read:

```mathematica
In[17]:= Export["/tmp/tut20_o.mx", {LinkedList[{1, 2, 3}], Compile[{{t, _Real}}, t^2 + 1]}];

In[18]:= o = Import["/tmp/tut20_o.mx"];

In[19]:= {Normal[o[[1]]], o[[2]][1.5]}
Out[19]= {{1, 2, 3}, 3.25}
```

## 3. Saving definitions

`Export` saves a *value*. To save what a symbol *means*, its rules, attributes,
options and messages, use `DumpSave`. `Get` puts them back:

```mathematica
In[20]:= area[r_] := Pi r^2; area[w_, h_] := w h; area::usage = "area[r] or area[w, h]";

In[21]:= DumpSave["/tmp/tut20_d.mx", area]
Out[21]= {area}

In[22]:= ClearAll[area]; area[2]
Out[22]= area[2]

In[23]:= Get["/tmp/tut20_d.mx"]

In[24]:= {area[2], area[2, 5], area::usage}
Out[24]= {4 Pi, 10, "area[r] or area[w, h]"}
```

Values that a function has remembered are definitions too, so this is a way to
keep the results of a long computation:

```mathematica
In[25]:= fib[n_] := fib[n] = fib[n - 1] + fib[n - 2]; fib[1] = fib[2] = 1; fib[150]
Out[25]= 9969216677189303386214405760200

In[26]:= DumpSave["/tmp/tut20_fib.mx", fib];

In[27]:= ClearAll[fib]; Get["/tmp/tut20_fib.mx"]; Length[DownValues[fib]]
Out[27]= 151
```

`DumpSave["file.mx"]` saves every symbol you have defined in the session.

!!! note "Loading adds to what is there"
    `Get` of a definitions file works like reading the definitions from source: a
    rule replaces one with the same left-hand side, and other rules stay. Use
    `ClearAll` first if you want exactly what was saved.

```mathematica
In[28]:= m[1] = "saved"; DumpSave["/tmp/tut20_m.mx", m]; ClearAll[m];

In[29]:= m[1] = "new"; m[2] = "kept"; Get["/tmp/tut20_m.mx"]; {m[1], m[2]}
Out[29]= {"saved", "kept"}
```

## 4. Saving a package

Name a context to save every symbol in it. A package usually keeps its helper
functions in a private context, which must be named as well:

```mathematica
In[30]:= BeginPackage["Shapes`"];

In[31]:= perimeter::usage = "perimeter[w, h]";

In[32]:= Begin["`Private`"];

In[33]:= twice[x_] := 2 x; perimeter[w_, h_] := twice[w + h];

In[34]:= End[]; EndPackage[];

In[35]:= perimeter[2, 3]
Out[35]= 10

In[36]:= DumpSave["/tmp/tut20_p.mx", {"Shapes`", "Shapes`Private`"}]
Out[36]= {"Shapes`", "Shapes`Private`"}
```

In a new session, `Get["/tmp/tut20_p.mx"]` restores the package and puts its
context on `$ContextPath`, so `perimeter` can be used by its short name at once.

## 5. Looking before evaluating

What `Import` returns is evaluated, like any other result. To see a stored
expression as it was written, ask for the element `"HeldExpression"`:

```mathematica
In[37]:= Export["/tmp/tut20_h.mx", Unevaluated[1 + 1]];

In[38]:= Import["/tmp/tut20_h.mx"]
Out[38]= 2

In[39]:= Import["/tmp/tut20_h.mx", {"MX", "HeldExpression"}]
Out[39]= HoldComplete[1 + 1]
```

!!! warning "A file from someone else"
    An MX file can contain code. `Get` and `Import` run it, just as `Get` runs a
    source file, so load only files you trust.

## 6. Bytes in memory

`BinarySerialize` gives the contents such a file would have as a `ByteArray`, and
`BinaryDeserialize` reads them back. A second argument is wrapped around the
result before it is evaluated:

```mathematica
In[40]:= bytes = BinarySerialize[{1, x, "s"}]; Head[bytes]
Out[40]= ByteArray

In[41]:= BinaryDeserialize[bytes]
Out[41]= {1, x, "s"}

In[42]:= BinaryDeserialize[BinarySerialize[Unevaluated[2 + 2]], Hold]
Out[42]= Hold[2 + 2]
```

For large data use a file: a `ByteArray` is a list of Integers, which takes much
more memory than the bytes it stands for.

## 7. Compression

Files are not compressed unless you ask, because that is the fastest choice.
`CompressionMethod` takes `"ZLIB"` or `"ZSTD"`, and `CompressionLevel` an
integer:

```mathematica
In[43]:= Export["/tmp/tut20_z.mx", Range[10^6]]; FileSize["/tmp/tut20_z.mx"]
Out[43]= 8000119

In[44]:= Export["/tmp/tut20_z.mx", Range[10^6], CompressionMethod -> "ZLIB"]; FileSize["/tmp/tut20_z.mx"] < 2 10^6
Out[44]= True

In[45]:= Import["/tmp/tut20_z.mx"] === Range[10^6]
Out[45]= True
```

`Import` needs no option: the file says how it was compressed. Both libraries
are optional parts of a build, so a compressed file can be read only where its
library was included.

## 8. Speed

Seconds, the best of several runs on an x86-64 Mac:

| Data | `Export` MX | `Import` MX | `Put` | `Get` of text |
|---|---:|---:|---:|---:|
| 10^6 packed reals | 0.007 | 0.003 | 1.96 | 0.66 |
| 10^7 packed reals | 0.051 | 0.046 | | |
| 50 000 symbolic terms | 0.019 | 0.22 | 0.13 | 0.48 |

Arrays gain the most, since nothing is converted to decimal digits and back. For
symbolic data most of the reading time is spent evaluating the result; reading
the same terms with `"HeldExpression"` takes 0.09 s.

## 9. When something goes wrong

A failure is a message and `$Failed`, never part of a value. Checksums find a
file that was damaged or cut short, and a definitions file is checked as a whole
before the first definition changes:

```mathematica
In[46]:= Export["/tmp/tut20_bad.txt", "not an MX file", "Text"]; Import["/tmp/tut20_bad.txt", "MX"]
Out[46]= $Failed

In[47]:= BinaryDeserialize[ByteArray[{1, 2, 3}]]
Out[47]= $Failed
```

| Message | Meaning |
|---|---|
| `mxfmt` | not an MX file of Mathilda (other systems use the extension for formats of their own) |
| `mxcor` | the file is damaged or incomplete |
| `mxver` | written by a newer version, in a form this one cannot read |
| `mxcodec` | compressed by a method this build does not include |
| `mxdefs` | the file holds definitions: load it with `Get` |

Writing is all or nothing as well. The new file replaces the old one only when it
is complete, so an interrupted `Export` leaves the previous file as it was.

The format does not depend on the platform: a file can be moved between
operating systems and processors. Its layout is described in the
[format specification](https://github.com/stblake/mathilda/blob/main/docs/design/mx_format.md).

See also the reference pages of [`DumpSave`](../documentation/file-io/DumpSave.md),
[`BinarySerialize`](../documentation/file-io/BinarySerialize.md),
[`Export`](../documentation/file-io/Export.md) and
[`Import`](../documentation/file-io/Import.md).
