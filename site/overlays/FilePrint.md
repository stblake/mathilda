### Worked examples

```mathematica
In[1]:= Export["/tmp/mathilda_fileprint.txt", "one\ntwo\nthree\nfour"];
In[2]:= FilePrint["/tmp/mathilda_fileprint.txt"]  (* prints all four lines and returns Null *)
In[3]:= FilePrint["/tmp/mathilda_fileprint.txt", 2]  (* prints the first two lines: one, two *)
In[4]:= FilePrint["/tmp/mathilda_fileprint.txt", -1]  (* prints the last line: four *)
In[5]:= FilePrint["/tmp/mathilda_fileprint.txt", 2 ;; 3]  (* prints lines 2 to 3: two, three *)
In[6]:= FilePrint["/tmp/mathilda_fileprint.txt", -1 ;; 1 ;; -1]  (* prints the lines in reverse order *)
In[7]:= FilePrint["/tmp/mathilda_fileprint.txt", 2] === Null  (* the text is printed, not returned *)
In[8]:= ReadList["/tmp/mathilda_fileprint.txt", String, 2]  (* to get the lines as strings, use ReadList *)
In[9]:= Put[{x^2, "text"}, "/tmp/mathilda_fileprint.m"]; FilePrint["/tmp/mathilda_fileprint.m"]  (* see exactly what Put wrote, quotes included *)
In[10]:= Quiet[FilePrint["/tmp/mathilda_fileprint_missing.txt"]]  (* a file that cannot be opened *)
```

### Notes

`FilePrint` copies the text of a file to the terminal. Nothing is parsed or evaluated. Since
the value is `Null`, the printed text does not appear as an output above; the notes say what
is printed.

- A count larger than the number of lines prints the whole file.
- In `m ;; n ;; s`, negative positions count from the end and a negative step goes backwards.
- To use the contents in a computation: `ReadString` for the whole text, `ReadList` with
  `String` for the lines, `Get` to evaluate them.
