---
source:
  - src/frontend.c
  - src/term/term_slash.h
---
**Algorithm.** `builtin_slashcommand` manages the REPL's slash-command registry. With no arguments it lists every command (`slash_list`) as `"/name" -> "summary"`, the eight built-in ones first. Otherwise the first argument must be a string (`SlashCommand::string`), and a leading `/` is stripped. The name must be a letter followed by letters and digits, at most 32 characters (`term_slash_valid_name`); otherwise the result is `SlashCommand::name` and `$Failed`. A built-in command name is `SlashCommand::builtin` and `$Failed`. With one argument, the result is the stored summary or `None`. With `None` as the function, the command is removed. Otherwise a copy of `f` and the optional summary are stored with `term_slash_add_mod`, tagged with the mod currently loading (`frontend_set_mod_owner`), and the call returns `"/name"`.

**Data structures.** The registry in `src/term/term_slash.c`: one `TermSlashCmd` record per command (name, summary, kind, owning mod, and the function as an owned `Expr*` payload freed by `free_expr_payload`). The built-ins come from the `FE_BUILTIN_CMDS` table.

**Complexity / limits.** Lookup and insertion are linear in the small number of commands. The commands are recorded in every mode, but only the interactive REPL dispatches a `/name text` line, as `f["text"]`. More than three arguments is `SlashCommand::argb`. The symbol lives in the ``Mathilda` `` context.
