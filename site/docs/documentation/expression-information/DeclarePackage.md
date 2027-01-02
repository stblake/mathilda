# DeclarePackage

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DeclarePackage["context`", {"name1", "name2", ...}]`**

declares that Needs\["context\`"\]

<details>
<summary>Notes</summary>

should automatically be executed if a symbol with any of the specified names is ever used. The symbols are created in context\`, which is put on $ContextPath; returns "context\`".

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= DeclarePackage["FreshTestPkg`", {"freshTestF"}]
Out[1]= "FreshTestPkg`"
```

### Applications (8)

A small package file

```mathematica
In[2]:= s = OpenWrite["/tmp/mathildaShapes.m"]; WriteString[s, "BeginPackage[\"mathildaShapes`\"]; disk[r_] := Pi r^2; ball[r_] := 4/3 Pi r^3; EndPackage[];"]; Close[s]
Out[2]= "/tmp/mathildaShapes.m"
```

Announce two names; the file is not read yet

```mathematica
In[3]:= PrependTo[$Path, "/tmp"]; DeclarePackage["mathildaShapes`", {"disk", "ball"}]
Out[3]= "mathildaShapes`"
```

The package is not loaded

```mathematica
In[4]:= MemberQ[$Packages, "mathildaShapes`"]
Out[4]= False
```

The names already belong to the package

```mathematica
In[5]:= Context[disk]
Out[5]= "mathildaShapes`"
```

The first use loads the file, then evaluates

```mathematica
In[6]:= disk[2]
Out[6]= 4 Pi
```

Now it is loaded

```mathematica
In[7]:= MemberQ[$Packages, "mathildaShapes`"]
Out[7]= True
```

The other name works too

```mathematica
In[8]:= ball[3]
Out[8]= 36 Pi
```

A context name must end in a backquote

```mathematica
In[9]:= Check[DeclarePackage["Shapes", "disk"], "invalid context"]
Out[9]= "invalid context"
```

## Implementation notes

**Algorithm.** `builtin_declare_package` checks the context name (`DeclarePackage::cxt`) and the list of names (`DeclarePackage::strs`) and
puts the context at the front of `$ContextPath`. Each name becomes a symbol in that context. If the symbol has no definition, it receives a
delayed value, a stub, that calls ``Internal`DeclarePackageLoad``.

Evaluating the symbol, alone or as the head of a call, runs the stub. `builtin_declare_package_load` first removes the stubs of all names
declared for the context (`decl_unstub`), then evaluates `Needs` for it and returns the symbol. The evaluator
continues with the definitions that the package has made. If the file is missing, the messages of `Needs` and `Get` say so and the
symbol stays unevaluated.

**Data structures.** An array of pairs of context and symbol name records the stubs. The stubs are ordinary OwnValues, so the evaluator
has no special case.

**Complexity / limits.** Linear in the number of names. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [$ContextPath](../../scoping-constructs/$ContextPath/), [Protected](../../expression-information/Protected/), [OwnValues](../../assignment-and-rules/OwnValues/)

- Source: [`src/context.c`](https://github.com/stblake/mathilda/blob/main/src/context.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)

## Notes & additional examples

### Notes

``DeclarePackage["ctx`", {"name1", ...}]`` arranges that ``Needs["ctx`"]`` is executed the first time one of the symbols is evaluated. It returns the
context and puts it on `$ContextPath`. One name can be given without a list. This keeps the start of a session
fast when a package is large and not always needed: put the declaration in an initialisation file.

The names must be those that the package exports. A symbol that already has a definition is left alone. Assigning to a declared symbol before
its first use replaces the declaration for that symbol and does not load the package.
