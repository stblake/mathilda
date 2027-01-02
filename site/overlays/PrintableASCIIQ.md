### Worked examples

```mathematica
In[1]:= PrintableASCIIQ["Hello, world!"]  (* letters, punctuation and the space are all printable *)
In[2]:= PrintableASCIIQ["two\nlines"]  (* a newline is a control character *)
In[3]:= PrintableASCIIQ["caf\:00e9"]  (* an accented letter is outside ASCII *)
In[4]:= PrintableASCIIQ[{"abc", "a\tb", "x^2 ~ 1"}]  (* threads over lists *)
In[5]:= PrintableASCIIQ[""]  (* an empty string has no character that fails *)
In[6]:= PrintableASCIIQ[42]  (* False for anything that is not a string *)
In[7]:= Select[Range[0, 127], PrintableASCIIQ[FromCharacterCode[#]] &] === Range[32, 126]  (* exactly the codes 32 to 126 *)
In[8]:= Select[Characters["na\:00efve \[Alpha]"], ! PrintableASCIIQ[#] &] // Length  (* find the characters that need attention *)
```

### Notes

`PrintableASCIIQ["string"]` is `True` when every character has a code from 32, the space, to
126, the tilde. Tabs, newlines and other control characters give `False`, and so does every
character beyond ASCII. Use it to check text before it goes into a file name, a protocol or a
program that only takes plain ASCII.
