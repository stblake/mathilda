### Worked examples

```mathematica
In[1]:= StringReplace["foo bar", WordBoundary -> "|"]  (* both ends of every word *)
In[2]:= StringReplace["cat concat", WordBoundary ~~ "cat" ~~ WordBoundary -> "dog"]  (* replace a whole word only *)
In[3]:= StringCases["the theme of them", WordBoundary ~~ "the" ~~ LetterCharacter ...]  (* words that begin with "the" *)
In[4]:= StringCount["a cat, a hat", WordBoundary ~~ "a" ~~ WordBoundary]  (* count a word, not the letter *)
In[5]:= StringCases["New York City", WordBoundary ~~ c : LetterCharacter :> c]  (* the initials *)
In[6]:= StringCases["x_1 y", WordBoundary ~~ _]  (* the underscore counts as part of a word *)
```

### Notes

`WordBoundary` matches the empty text between a word character and something else, or at an end
of the string next to a word character. It uses up no characters. Letters, digits and the
underscore are word characters here, so `"x_1"` is one word, while an apostrophe or a hyphen
divides one: `"don't"` has a boundary on each side of the `'`.
