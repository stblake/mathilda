### Worked examples

```mathematica
In[1]:= s = StringToStream["header;body;tail"];  (* a stream over a string *)
```

```mathematica
In[1]:= ReadString[s, ";"]  (* read up to the terminator, which stays unread *)
```

```mathematica
In[1]:= Read[s, Character]  (* the next character is the terminator itself *)
```

```mathematica
In[1]:= ReadString[s, {";", "!"}]  (* a list of terminators: the first that occurs wins *)
```

```mathematica
In[1]:= Skip[s, Character]; ReadString[s]  (* the rest of the stream *)
```

```mathematica
In[1]:= ReadString[s]  (* at the end: EndOfFile *)
```

```mathematica
In[1]:= Close[s]; f = FileNameJoin[{$TemporaryDirectory, "mthdoc_rs_b5.txt"}]; WriteString[f, "one\r\ntwo\n"]; Close[f]; ToCharacterCode[ReadString[f]]  (* a file read whole, CRLF bytes intact *)
```

```mathematica
In[1]:= {ReadString[f, "\r\n"], DeleteFile[f]}  (* a file name is read from the start each time *)
```

### Notes

- `ReadString["file"]` reads a whole file without opening a stream; `ReadString[stream]` reads from the current point and advances it.
- With a terminator (a string or a list), reading stops before the first occurrence, which is left unread.
- The bytes are returned exactly as they are, CRLF line ends included. At the end the result is `EndOfFile`.
- A file that cannot be opened emits `OpenRead::noopen` and gives `$Failed`. Attributes: `Protected`.
