# $Packages

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

$Packages is the list of contexts of the packages loaded in this session, most recent first. BeginPackage\["ctx\`"\] puts "ctx\`" at its front; Needs loads a context only when it is not listed here.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The built-in contexts are listed from the start

```mathematica
In[1]:= MemberQ[$Packages, "System`"]
Out[1]= True
```

The end of the initial list

```mathematica
In[2]:= Take[$Packages, -2]
Out[2]= {"System`", "Global`"}
```

A list of context strings

```mathematica
In[3]:= ListQ[$Packages] && AllTrue[$Packages, StringQ]
Out[3]= True
```

A package opened with BeginPackage is put at the front

```mathematica
In[4]:= BeginPackage["B6PkgDemo`"]; hb6::usage = "hb6"; EndPackage[]; First[$Packages]
Out[4]= "B6PkgDemo`"
```

Already listed, so Needs does not try to load a file

```mathematica
In[5]:= Needs["B6PkgDemo`"]
```

## Implementation notes

**Algorithm.** `context_init` publishes the initial list `{"Mathilda`", "System`", "Global`"}`. `BeginPackage` (except for internal kernel packages) records each package context with `packages_prepend`, which uses `prepend_unique` to move the context to the front or insert it there. `context_packages_contains` checks a context with `list_has_string`, extended by the kernel-context table. `Needs` uses that check to load each package once.

**Data structures.** An ordinary OwnValue holding a `List` of context strings, newest first.

**Complexity / limits.** Membership is linear in the number of loaded packages. The list holds names only: assigning to it changes what `Needs` considers loaded, but it does not unload anything.

**Attributes:** none registered.

## References

**See also:** [$ContextAliases](../../expression-information/$ContextAliases/), [Needs](../../expression-information/Needs/), [Association](../../data-structures/Association/), [List](../../lists-and-iteration/List/)

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$Packages` lists the contexts of every package loaded in the session, most recent first. It starts as `{"Mathilda`", "System`", "Global`"}`.
- `BeginPackage` records its context there, whether the package came from a file or was typed in. `Needs` consults the list to load each package only once. `Get` always reads the file again.
- The value is an ordinary list of strings. Test membership with `MemberQ` rather than comparing the whole list, because the contents depend on what the session has loaded.
