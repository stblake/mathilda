### Worked examples

```mathematica
In[1]:= StringCases["Hi! (ok)", PunctuationCharacter]  (* each punctuation character *)
In[2]:= StringDelete["\"Stop,\" she said.", PunctuationCharacter]  (* remove them all *)
In[3]:= StringSplit["red,green;blue", PunctuationCharacter]  (* split at any of them *)
In[4]:= StringCases["a+b=c", PunctuationCharacter]  (* ASCII symbols such as + and = count as well *)
In[5]:= StringMatchQ[{"Done.", "Done"}, __ ~~ PunctuationCharacter]  (* does the text end in punctuation? *)
In[6]:= StringCount["One. Two! Three?", PunctuationCharacter]
```

### Notes

`PunctuationCharacter` matches one punctuation character: `.`, `,`, `;`, `!`, quotes, brackets,
dashes and so on, and also the symbols of ASCII such as `+`, `$` and `=`. Spaces, letters and
digits do not match. To pick out certain marks only, list them: `"." | "!" | "?"`.
