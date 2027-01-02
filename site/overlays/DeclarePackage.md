### Worked examples

```mathematica
In[1]:= s = OpenWrite["/tmp/mathildaShapes.m"]; WriteString[s, "BeginPackage[\"mathildaShapes`\"]; disk[r_] := Pi r^2; ball[r_] := 4/3 Pi r^3; EndPackage[];"]; Close[s]  (* A small package file *)
In[2]:= PrependTo[$Path, "/tmp"]; DeclarePackage["mathildaShapes`", {"disk", "ball"}]  (* Announce two names; the file is not read yet *)
In[3]:= MemberQ[$Packages, "mathildaShapes`"]  (* The package is not loaded *)
In[4]:= Context[disk]  (* The names already belong to the package *)
In[5]:= disk[2]  (* The first use loads the file, then evaluates *)
In[6]:= MemberQ[$Packages, "mathildaShapes`"]  (* Now it is loaded *)
In[7]:= ball[3]  (* The other name works too *)
In[8]:= Check[DeclarePackage["Shapes", "disk"], "invalid context"]  (* A context name must end in a backquote *)
```

### Notes

``DeclarePackage["ctx`", {"name1", ...}]`` arranges that ``Needs["ctx`"]`` is executed the first time one of the symbols is evaluated. It returns the
context and puts it on `$ContextPath`. One name can be given without a list. This keeps the start of a session
fast when a package is large and not always needed: put the declaration in an initialisation file.

The names must be those that the package exports. A symbol that already has a definition is left alone. Assigning to a declared symbol before
its first use replaces the declaration for that symbol and does not load the package.
