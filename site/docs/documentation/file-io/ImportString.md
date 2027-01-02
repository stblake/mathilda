# ImportString

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ImportString["data", "format"]`**

imports data in the given format from a string, as Import does from a file: "Text", "String", "Lines", "Words", "Table", "Package" (evaluates the string), "Image", "MTX", "HDF5" and the other formats and elements of Import.

**`ImportString["data"]`**

finds the format from the contents: images, HDF5, NetCDF, GRIB, Parquet and Matrix Market data by their signatures, two or more lines with the same number of fields as "Table", anything else as "Text".

<details>
<summary>Notes</summary>

The string is always the data itself: ImportString never retrieves a URL (ImportString\["https://..."\] is that text; use Import for a URL), and evaluates nothing unless the format "Package" is given.

</details>

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= ImportString["1 2\n3 4.5"]
Out[1]= {{1, 2}, {3, 4.5}}

In[2]:= ImportString["one two\nthree", "Lines"]
Out[2]= {"one two", "three"}

In[3]:= ImportString["a = 3; a^2", "Package"]
Out[3]= 9
```

### Applications (13)

Lines with the same number of fields are read as a table

```mathematica
In[4]:= ImportString["1 2 3\n4 5 6"]
Out[4]= {{1, 2, 3}, {4, 5, 6}}
```

Anything else is text

```mathematica
In[5]:= ImportString["Dear reader,\nthis is text."]
Out[5]= "Dear reader,\nthis is text."
```

Name the format to be sure of it

```mathematica
In[6]:= ImportString["x 1.5\ny 2.5", "Table"]
Out[6]= {{"x", 1.5}, {"y", 2.5}}
```

Numbers arrive as numbers

```mathematica
In[7]:= Total[ImportString["10 20\n30 40", "Table"]]
Out[7]= {40, 60}
```

A list of lines

```mathematica
In[8]:= ImportString["one\ntwo\nthree", "Lines"]
Out[8]= {"one", "two", "three"}
```

A list of words

```mathematica
In[9]:= ImportString["to be or not to be", "Words"] // Tally
Out[9]= {{"to", 2}, {"be", 2}, {"or", 1}, {"not", 1}}
```

Only the format Package evaluates the string

```mathematica
In[10]:= {ImportString["2 + 3"], ImportString["2 + 3", "Package"]}
Out[10]= {"2 + 3", 5}
```

String keeps every character, Text drops the final newline

```mathematica
In[11]:= {ImportString["a\n", "Text"], ImportString["a\n", "String"]}
Out[11]= {"a", "a\n"}
```

Recognised by its first line; a sparse matrix

```mathematica
In[12]:= mtx = "%%MatrixMarket matrix coordinate real general\n2 2 2\n1 1 5\n2 2 7\n"; Normal[ImportString[mtx]]
Out[12]= {{5.0, 0.0}, {0.0, 7.0}}
```

One element of a format

```mathematica
In[13]:= ImportString[mtx, {"MTX", "Dimensions"}]
Out[13]= {2, 2}
```

The string is the data; no address is ever fetched

```mathematica
In[14]:= ImportString["https://example.com"]
Out[14]= "https://example.com"
```

An unknown format

```mathematica
In[15]:= Quiet[ImportString["a b", "NoSuchFormat"]]
Out[15]= $Failed
```

The same as importing a file with these contents

```mathematica
In[16]:= Export["/tmp/mathilda_importstring.txt", "5 6\n7 8"]; ImportString[ReadString["/tmp/mathilda_importstring.txt"]] === Import["/tmp/mathilda_importstring.txt", "Table"]
Out[16]= True
```

## Implementation notes

**Algorithm.** `builtin_importstring` writes the data to a temporary file and imports that file, so
every format of `Import` works without a second reader. `string_bytes` turns the string into
bytes: its UTF-8 text, or, when all characters are below 256 and the bytes begin like a known
binary format, those bytes themselves, so that the characters of an image file can be
given as a string. `import_temp` then calls the same `import_file` as `Import`, with the
remaining arguments passed on, and removes the file.

With no format given and a file name that says nothing, `sniff_format` chooses from the
contents: signatures of images and scientific formats first, then `"Table"` for at least two
lines with the same number of fields, then `"Text"`.

**Data structures.** A byte buffer and the temporary file.

**Complexity / limits.** Two passes over the data plus the import itself. A first argument that is
not a string gives `ImportString::string` and the call stays unevaluated. An unknown format
gives `Import::fmtnosup` and `$Failed`; an option the format does not take gives
`Import::optx`. If the temporary file cannot be written the result is `$Failed` with
`ImportString::tmpfile`. `Protected`.

- `Protected`.
- With no format: images, HDF5, netCDF, GRIB, Parquet and Matrix Market data are
  recognised by their signatures. Text whose lines, two or more and with no blank
  line between them, all have the same number of white-space separated fields is a
  `"Table"`. Anything else is `"Text"`.
- Binary data may be a string from `Import[file, "String"]`, or have one character
  (code 0 to 255) per byte.
- Nothing in the string is evaluated unless the format `"Package"` is given;
  no format is ever inferred as `"Package"`.
- A first argument that is not a string gives `ImportString::string` and stays
  unevaluated. A format that `Import` does not have gives `Import::fmtnosup` and
  `$Failed`.

**Attributes:** `Protected`.

## References

**See also:** [Import](../../file-io/Import/), [Protected](../../expression-information/Protected/), [$Failed](../../control-flow/$Failed/)

- Source: [`src/imageio.c`](https://github.com/stblake/mathilda/blob/main/src/imageio.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_import_url.c`](https://github.com/stblake/mathilda/blob/main/tests/test_import_url.c)

## Notes & additional examples

### Notes

`ImportString["data", "format"]` reads a string as `Import` reads a file. The second argument is
a format name or a list `{"format", "element"}`.

| Format | Result |
|---|---|
| `"Text"` | the string, without a final newline |
| `"String"` | the string unchanged |
| `"Lines"`, `"Words"` | a list of strings |
| `"Table"` | a list of rows; fields are separated by white space, numbers converted |
| `"Package"` | the value of the last expression; the string is evaluated |
| `"Image"`, `"MTX"`, `"HDF5"`, ... | the other formats of `Import` |

Without a format the contents decide: images and the scientific formats are known by their
first bytes, two or more lines with equal numbers of fields are a table, and the rest is text.
For comma-separated data split the lines yourself:
`StringSplit[StringSplit[s, "\n"], ","]`.

`"Package"` runs the string as code, so do not use it on text you do not trust.
