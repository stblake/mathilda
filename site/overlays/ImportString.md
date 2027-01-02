### Worked examples

```mathematica
In[1]:= ImportString["1 2 3\n4 5 6"]  (* lines with the same number of fields are read as a table *)
In[2]:= ImportString["Dear reader,\nthis is text."]  (* anything else is text *)
In[3]:= ImportString["x 1.5\ny 2.5", "Table"]  (* name the format to be sure of it *)
In[4]:= Total[ImportString["10 20\n30 40", "Table"]]  (* numbers arrive as numbers *)
In[5]:= ImportString["one\ntwo\nthree", "Lines"]  (* a list of lines *)
In[6]:= ImportString["to be or not to be", "Words"] // Tally  (* a list of words *)
In[7]:= {ImportString["2 + 3"], ImportString["2 + 3", "Package"]}  (* only the format Package evaluates the string *)
In[8]:= {ImportString["a\n", "Text"], ImportString["a\n", "String"]}  (* String keeps every character, Text drops the final newline *)
In[9]:= mtx = "%%MatrixMarket matrix coordinate real general\n2 2 2\n1 1 5\n2 2 7\n"; Normal[ImportString[mtx]]  (* recognised by its first line; a sparse matrix *)
In[10]:= ImportString[mtx, {"MTX", "Dimensions"}]  (* one element of a format *)
In[11]:= ImportString["https://example.com"]  (* the string is the data; no address is ever fetched *)
In[12]:= Quiet[ImportString["a b", "NoSuchFormat"]]  (* an unknown format *)
In[13]:= Export["/tmp/mathilda_importstring.txt", "5 6\n7 8"]; ImportString[ReadString["/tmp/mathilda_importstring.txt"]] === Import["/tmp/mathilda_importstring.txt", "Table"]  (* the same as importing a file with these contents *)
```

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
