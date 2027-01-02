# SlashCommand

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SlashCommand["name", f, "summary"]`**

adds the interactive REPL command /name: typing "/name text" evaluates f\["text"\] (the trimmed rest of the line) and prints a non-Null result.

**`SlashCommand["name", f]`**

adds it without a summary.

**`SlashCommand["name", None]`**

removes it.

**`SlashCommand["name"]`**

gives its summary, or None.

**`SlashCommand[]`**

lists every command as "/name" -\> "summary".

<details>
<summary>Notes</summary>

Names are a letter followed by letters and digits, at most 32 characters; the REPL's own commands (/help, /theme, ...) cannot be redefined. Usually called from ~/.mathilda/init.m or a file in ~/.mathilda/mods/. Attributes: Protected.

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Define /n; typing "/n Pi" would print Pi to 30 digits

```mathematica
In[1]:= SlashCommand["n", Function[s, N[ToExpression[s], 30]], "30 digits: /n Pi"]
Out[1]= "/n"
```

The summary of a command

```mathematica
In[2]:= SlashCommand["n"]
Out[2]= "30 digits: /n Pi"
```

User commands are listed after the built-in ones

```mathematica
In[3]:= Last[SlashCommand[]]
Out[3]= "/n" -> "30 digits: /n Pi"
```

```mathematica
In[4]:= First[SlashCommand[]]
Out[4]= "/help" -> "list the commands and keys"
```

Removing it; None means no such command

```mathematica
In[5]:= SlashCommand["n", None]; SlashCommand["n"]
Out[5]= None
```

A leading slash in the name is ignored

```mathematica
In[6]:= SlashCommand["/sq", #^2 &]
Out[6]= "/sq"
```

Built-in commands cannot be redefined

```mathematica
In[7]:= SlashCommand["help", f]
Out[7]= $Failed
```

A name must start with a letter

```mathematica
In[8]:= SlashCommand["1bad", f]
Out[8]= $Failed
```

## Implementation notes

**Algorithm.** `builtin_slashcommand` manages the REPL's slash-command registry. With no arguments it lists every command (`slash_list`) as `"/name" -> "summary"`, the eight built-in ones first. Otherwise the first argument must be a string (`SlashCommand::string`), and a leading `/` is stripped. The name must be a letter followed by letters and digits, at most 32 characters (`term_slash_valid_name`); otherwise the result is `SlashCommand::name` and `$Failed`. A built-in command name is `SlashCommand::builtin` and `$Failed`. With one argument, the result is the stored summary or `None`. With `None` as the function, the command is removed. Otherwise a copy of `f` and the optional summary are stored with `term_slash_add_mod`, tagged with the mod currently loading (`frontend_set_mod_owner`), and the call returns `"/name"`.

**Data structures.** The registry in `src/term/term_slash.c`: one `TermSlashCmd` record per command (name, summary, kind, owning mod, and the function as an owned `Expr*` payload freed by `free_expr_payload`). The built-ins come from the `FE_BUILTIN_CMDS` table.

**Complexity / limits.** Lookup and insertion are linear in the small number of commands. The commands are recorded in every mode, but only the interactive REPL dispatches a `/name text` line, as `f["text"]`. More than three arguments is `SlashCommand::argb`. The symbol lives in the ``Mathilda` `` context.

**Attributes:** `Protected`.

## References

**See also:** [Null](../../control-flow/Null/), [None](../../expression-information/None/), [$Failed](../../control-flow/$Failed/), [Protected](../../expression-information/Protected/)

- Source: [`src/frontend.c`](https://github.com/stblake/mathilda/blob/main/src/frontend.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_term_menus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_term_menus.c)

## Notes & additional examples

### Notes

- `SlashCommand["name", f, "summary"]` adds `/name` to the interactive REPL. Typing `/name text` evaluates `f["text"]`, with `"text"` the trimmed rest of the line, and prints the result unless it is `Null`. The summary appears in the `/` menu and in `/help`. The call returns `"/name"`.
- Names are a letter followed by letters and digits, at most 32 characters; an invalid name is `SlashCommand::name` and `$Failed`. The built-in commands `/help`, `/theme`, `/history`, `/timing`, `/statusline`, `/clear`, `/mods` and `/quit` are reserved (`SlashCommand::builtin`, `$Failed`).
- Commands are recorded in every mode, but only the interactive REPL runs them. They are usually defined in `~/.mathilda/init.m` or a mod file under `~/.mathilda/mods/`.
- Attributes: `Protected`. Context: ``Mathilda` ``.
