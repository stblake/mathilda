### Worked examples

```mathematica
In[1]:= Head["abc"]  (* String is the head of every string *)
In[2]:= {MatchQ["abc", _String], MatchQ[abc, _String]}  (* and _String the pattern for one *)
In[3]:= Cases[{1, "two", three, "four"}, _String]  (* pick out the strings *)
In[4]:= greet[name_String] := "Hello, " <> name; {greet["Ann"], greet[5]}  (* define a function for strings only *)
In[5]:= StringQ["abc"] === (Head["abc"] === String)  (* StringQ makes the same test *)
In[6]:= Export["/tmp/mathilda_string.txt", "first line\nsecond line"]; Read["/tmp/mathilda_string.txt", String]  (* in Read it means: read one line *)
In[7]:= Close["/tmp/mathilda_string.txt"]; ReadList["/tmp/mathilda_string.txt", String]  (* all lines of a file *)
In[8]:= Head[String]  (* the word itself is an ordinary symbol *)
In[9]:= AtomQ["abc"]  (* a string has no parts, so String["abc"] is not how one is built *)
```

### Notes

`String` is the head of string objects. It is used in patterns (`_String`, `s_String`) and in
tests. A string is an atom: `Length["abc"]` is 0, and the characters are reached with
`Characters`, `StringTake` or `StringPart`. To turn an expression into a string use `ToString`.

As a type in `Read` and `ReadList`, `String` reads the rest of the current line, without its
newline.
