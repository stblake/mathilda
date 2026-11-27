# $ContextPath

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

$ContextPath is a list of contexts used (in order) to resolve bare identifiers to existing qualified symbols, and whose symbols print without their context. Set by BeginPackage\[\] and EndPackage\[\], or assigned directly (e.g. AppendTo\[$ContextPath, "ctx\`"\]); a Set to anything but a list of context strings emits $ContextPath::cxlist.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Foo`bar = 1; AppendTo[$ContextPath, "Foo`"]; {Names["bar"], Hold[Foo`bar]}
Out[1]= {{"bar"}, Hold[bar]}
```

### Applications (3)

```mathematica
In[2]:= $ContextPath
Out[2]= {"Global`", "Mathilda`", "System`"}

In[3]:= BeginPackage["MyPkg`"]

In[4]:= $ContextPath
Out[4]= {"MyPkg`", "System`"}
```

## Implementation notes

Not a builtin: `$ContextPath` is a symbol whose OwnValue tracks the internal search path `g_path` (a `char**` of context strings, most-specific first) in `src/context.c`. `republish_state` rebuilds it via `publish_own("$ContextPath", context_path_as_list())`, which materialises the `g_path` entries into a `List` of strings. It is `ATTR_PROTECTED`; the list is only mutated by `BeginPackage` (which resets the path to `{ctx`, System`}` plus any `Needs` contexts) and `EndPackage` (which prepends the just-closed package context). `context_resolve_name` walks this path in order to resolve a bare name to an existing qualified symbol.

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

**See also:** [$Context](../../scoping-constructs/$Context/), [Begin](../../scoping-constructs/Begin/), [BeginPackage](../../scoping-constructs/BeginPackage/), [End](../../scoping-constructs/End/), [EndPackage](../../scoping-constructs/EndPackage/), [Set](../../assignment-and-rules/Set/), [SetDelayed](../../assignment-and-rules/SetDelayed/)

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

`$ContextPath` is the ordered list of contexts searched to resolve bare identifiers to existing qualified symbols. It is read-only for direct assignment and is modified by `BeginPackage` and `EndPackage`.
