### Worked examples

```mathematica
In[1]:= StringLength["hello"]  (* the number of characters *)
In[2]:= StringLength[""]  (* an empty string *)
In[3]:= StringLength[{"one", "three", "seven"}]  (* threads over lists *)
In[4]:= StringLength["a b\n"]  (* spaces and the newline count *)
In[5]:= StringLength["caf\:00e9"]  (* characters are counted, not bytes *)
In[6]:= StringLength[ToString[100!]]  (* the number of digits of 100! *)
In[7]:= StringLength["Mathilda"] === Length[Characters["Mathilda"]]
In[8]:= MaximalBy[StringSplit["a quick brown elephant"], StringLength]  (* the longest word *)
In[9]:= StringPadLeft[ToString[#], 5] & /@ {1, 22, 333} // StringLength  (* check that a column has one width *)
In[10]:= Quiet[StringLength[42]]  (* a number is not a string; the call stays as it is, use ToString first *)
```

### Notes

`StringLength["string"]` counts characters, one for each Unicode code point. A letter written as a
base letter followed by a combining accent therefore counts as two. A special character entered by
name, such as `\[Alpha]`, is one character.

An argument that is not a string gives the message `StringLength::string`. For the number of bytes
in a file use `FileSize`.
