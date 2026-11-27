### Worked examples

```mathematica
In[1]:= SlashCommand["n", Function[s, N[ToExpression[s], 30]], "30 digits: /n Pi"]  (* define /n; typing "/n Pi" would print Pi to 30 digits *)
```

```mathematica
In[1]:= SlashCommand["n"]  (* the summary of a command *)
```

```mathematica
In[1]:= Last[SlashCommand[]]  (* user commands are listed after the built-in ones *)
```

```mathematica
In[1]:= First[SlashCommand[]]
```

```mathematica
In[1]:= SlashCommand["n", None]; SlashCommand["n"]  (* removing it; None means no such command *)
```

```mathematica
In[1]:= SlashCommand["/sq", #^2 &]  (* a leading slash in the name is ignored *)
```

```mathematica
In[1]:= SlashCommand["help", f]  (* built-in commands cannot be redefined *)
```

```mathematica
In[1]:= SlashCommand["1bad", f]  (* a name must start with a letter *)
```

### Notes

- `SlashCommand["name", f, "summary"]` adds `/name` to the interactive REPL. Typing `/name text` evaluates `f["text"]`, with `"text"` the trimmed rest of the line, and prints the result unless it is `Null`. The summary appears in the `/` menu and in `/help`. The call returns `"/name"`.
- Names are a letter followed by letters and digits, at most 32 characters; an invalid name is `SlashCommand::name` and `$Failed`. The built-in commands `/help`, `/theme`, `/history`, `/timing`, `/statusline`, `/clear`, `/mods` and `/quit` are reserved (`SlashCommand::builtin`, `$Failed`).
- Commands are recorded in every mode, but only the interactive REPL runs them. They are usually defined in `~/.mathilda/init.m` or a mod file under `~/.mathilda/mods/`.
- Attributes: `Protected`. Context: ``Mathilda` ``.
