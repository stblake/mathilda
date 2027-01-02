### Worked examples

```mathematica
In[1]:= StringReplace["hello world", "o" -> "0"]  (* every match is replaced *)
In[2]:= StringReplace["the cat", {"the" -> "a", "cat" -> "dog"}]  (* several rules; the leftmost match wins at each position *)
In[3]:= StringReplace["abc123", a__ ~~ "123" :> a <> "!"]  (* a named piece of the match is bound into the right-hand side *)
In[4]:= StringReplace["2+3=5", d : DigitCharacter :> ToString[2 ToExpression[d]]]  (* the right-hand side is evaluated per match *)
In[5]:= StringReplace["abc123", x : DigitCharacter :> ToExpression[x]]  (* non-string values turn the result into a StringExpression *)
In[6]:= StringReplace["John Smith", RegularExpression["(\\w+) (\\w+)"] -> "$2 $1"]  (* with RegularExpression a string on the right is a template for $n *)
In[7]:= StringReplace["abc", "b" -> "$0"]  (* outside RegularExpression, $0 is literal text *)
In[8]:= StringReplace["aaaa", "a" -> "b", 2]  (* an occurrence limit: only the first two matches *)
In[9]:= StringReplace["Hello hello", "hello" -> "bye", IgnoreCase -> True]  (* case-insensitive matching *)
In[10]:= StringReplace["aaa+b", "a+" -> "x"]  (* by default a string on the left is literal text *)
In[11]:= StringReplace["aaa+b", "a+" -> "x", MetaCharacters -> Automatic]  (* with Automatic it is a regular expression *)
In[12]:= StringReplace["x" -> "y"]["xox"]  (* operator form *)
In[13]:= StringReplace["one\ntwo", StartOfLine -> "> "]  (* a position matches without using up text, so this inserts *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `IgnoreCase` | `False` | `True` treats upper and lower case letters as equal |
| `MetaCharacters` | `None` | how a plain string on the left of a rule is read; see below |

Values of `MetaCharacters`:

- `None`: the string is literal text, so `"a+"` matches only the two characters `a+`.
- `Automatic`: the string is read as a regular expression, as if it were written
  `RegularExpression["a+"]`; `$1` on the right then stands for the first group.
- A string of length 3 or a list of three strings is a valid value, but custom sets of
  metacharacters are not supported, and the call stays unevaluated.
- Anything else gives the message `StringReplace::meta`.

### Notes

- `StringReplace` scans left to right and replaces each non-overlapping match with the right-hand
  side of its rule, copying the text in between. Ties go to the order of the rules.
- Names on the left (`x : p`, `x_`, `x__`) are bound to the text they matched and substituted
  into the right-hand side before it is evaluated. Use `:>` when the right-hand side has to
  wait for these values.
- When a replacement is not a string, the result is a `StringExpression` of the pieces.
  `Sequence[...]` values splice in.
- `StringReplace[s, rules, n]` replaces at most `n` matches.
- A subject that is not a string or a list of strings gives `StringReplace::strse` and stays
  unevaluated. A list of subjects threads.
- See also: `StringReplaceList`, `StringDelete`, `StringCases`, `StringSplit`,
  `RegularExpression`.
