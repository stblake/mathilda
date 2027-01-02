### Worked examples

```mathematica
In[1]:= StringMatchQ["hello", "h" ~~ ___]  (* the whole string must match; ___ is zero or more characters *)
In[2]:= StringMatchQ["abc123", LetterCharacter .. ~~ DigitCharacter ..]  (* letters followed by digits *)
In[3]:= StringMatchQ[{"cat", "dog"}, "c" ~~ __]  (* threads over a list of subjects *)
In[4]:= StringMatchQ["apple.txt", "*.txt"]  (* the * wildcard inside a literal string *)
In[5]:= StringMatchQ["Hello", "H@"]  (* the @ wildcard: one or more characters that are not uppercase *)
In[6]:= StringMatchQ["Hello", "hello", IgnoreCase -> True]  (* case-insensitive *)
In[7]:= {StringMatchQ["aXa", x_ ~~ "X" ~~ x_], StringMatchQ["aXb", x_ ~~ "X" ~~ x_]}  (* a repeated name must match the same text *)
In[8]:= {StringMatchQ["12", x__ /; ToExpression[x] > 10], StringMatchQ["5", x__ /; ToExpression[x] > 10]}  (* a Condition is evaluated during the match *)
In[9]:= StringMatchQ["\:00fcber", LetterCharacter ..]  (* character classes are Unicode-aware *)
In[10]:= Select[{"2024", "v2", "17"}, StringMatchQ[DigitCharacter ..]]  (* operator form as a predicate *)
In[11]:= StringMatchQ["speling", "spelling", SpellingCorrection -> True]  (* the option is accepted but corrects nothing *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `IgnoreCase` | `False` | `True` treats upper and lower case letters as equal; any other value does not |
| `SpellingCorrection` | `False` | accepted with any value so that code which sets it still runs; no correction is made, and the match is exact either way |

To allow for small spelling differences compare the strings with `EditDistance`, for example
`EditDistance[s, "spelling"] <= 1`.

### Notes

- `StringMatchQ` asks whether the *whole* string matches. Use `StringContainsQ` for a substring.
- In a literal-string pattern `*` stands for any run of characters and `@` for one or more
  characters that are not uppercase letters. Write `"\\*"` and `"\\@"` for the characters
  themselves.
- The full string-pattern language is accepted: `~~`, `|`, `..`, the character classes,
  `Shortest` and `Longest`, `Except`, named patterns, `Condition` and `PatternTest`.
- A list of patterns is a set of alternatives.
- A subject that is not a string or a list of strings gives `StringMatchQ::strse`, and the call
  stays unevaluated.
- Compiled patterns are cached, so mapping one pattern over many strings compiles it once.
- See also: `StringContainsQ`, `StringStartsQ`, `StringFreeQ`, `MatchQ`.
