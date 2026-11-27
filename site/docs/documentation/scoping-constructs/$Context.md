# $Context

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`End[]`**

and EndPackage\[\], or assigned directly ($Context = "ctx\`").

<details>
<summary>Notes</summary>

$Context is a string giving the current context. New symbols are created in this context unless otherwise qualified. Set by Begin\[\], BeginPackage\[\],

</details>

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Foo`bar = 1; AppendTo[$ContextPath, "Foo`"]; {Names["bar"], Hold[Foo`bar]}
Out[1]= {{"bar"}, Hold[bar]}
```

### Applications (3)

```mathematica
In[2]:= $Context
Out[2]= "Global`"

In[3]:= Begin["foo`"]
Out[3]= "foo`"

In[4]:= $Context
Out[4]= "foo`"
```

## Implementation notes

Not a builtin: `$Context` is an ordinary symbol whose OwnValue mirrors the internal context state held in `src/context.c` (`g_current`, a heap string always ending in a backtick). Whenever `Begin`/`BeginPackage`/`End`/`EndPackage` change state, `republish_state` calls `publish_own("$Context", context_as_string())`, which clears the symbol's OwnValues and reinstalls a single string-valued rule. The symbol is marked `ATTR_PROTECTED` in `context_init` so the user cannot reassign it directly — mutation only flows through the context-stack builtins. `context_resolve_name` reads `g_current` to qualify bare identifiers at parse/lookup time.

- Ordinary, assignable symbols with no attributes, as in WL. Their OwnValues
  *are* the resolver's state; nothing is mirrored, so the symbols can never
  disagree with how names resolve and print.
- A `Set`/`SetDelayed` to anything other than a context string ending in
  `` ` `` emits `$Context::cxset`. Anything other than a list of such strings
  emits `$ContextPath::cxlist`. In both cases the old value is kept, and the
  assignment still returns its right-hand side. A `SetDelayed` is evaluated
  once and stored as a value.
- A value written some other way is read defensively: an invalid `$Context`
  reads as `"Global`"`, and invalid `$ContextPath` entries are skipped.
  `` System` `` is always visible.

**Attributes:** none registered.

## References

**See also:** [$ContextPath](../../scoping-constructs/$ContextPath/), [Begin](../../scoping-constructs/Begin/), [BeginPackage](../../scoping-constructs/BeginPackage/), [End](../../scoping-constructs/End/), [EndPackage](../../scoping-constructs/EndPackage/), [Set](../../assignment-and-rules/Set/), [SetDelayed](../../assignment-and-rules/SetDelayed/)

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`$Context` is the string giving the current context; new unqualified symbols are created here. It is read-only for direct assignment — change it through `Begin`, `BeginPackage`, `End`, and `EndPackage`.
