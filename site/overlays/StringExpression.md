### Worked examples

```mathematica
In[1]:= FullForm["a" ~~ x_ ~~ "b"]  (* the operator ~~ builds a StringExpression *)
In[2]:= "a" ~~ "b" ~~ "c"  (* neighbouring strings are joined *)
In[3]:= StringMatchQ["abc123", LetterCharacter .. ~~ DigitCharacter ..]  (* letters, then digits *)
In[4]:= StringCases["a1 b22 c", LetterCharacter ~~ DigitCharacter ..]  (* find every place where the sequence occurs *)
In[5]:= StringReplace["Smith, Ann", last__ ~~ ", " ~~ first__ :> first <> " " <> last]  (* name the pieces and rearrange them *)
In[6]:= StringMatchQ[{"abba", "abca"}, x_ ~~ y_ ~~ y_ ~~ x_]  (* the same name must match the same text *)
In[7]:= StringCases["<b>bold</b>", "<" ~~ t : LetterCharacter .. ~~ ">" ~~ s__ ~~ "</" ~~ t_ ~~ ">" :> {t, s}]  (* a tag and its contents *)
In[8]:= StringReplace["2+3", d : DigitCharacter :> 10 ToExpression[d]]  (* a result with parts that are not strings is a StringExpression *)
In[9]:= Attributes[StringExpression]
```

### Notes

`StringExpression[p1, p2, ...]`, written `p1 ~~ p2 ~~ ...`, is a string pattern: the parts must
match one after the other. Each part can be a string, `_` (one character), `__` (one or more),
`___` (any number), a class such as `DigitCharacter`, a position such as `EndOfString`, an
alternative `a | b`, a repetition `p ..`, a named pattern `x : p`, or a `RegularExpression`.

It means something only inside the string functions: `StringMatchQ`, `StringCases`,
`StringReplace`, `StringSplit` and so on. To join strings use `<>` (`StringJoin`), which gives a
string or nothing; `~~` also accepts patterns.
