### Worked examples

```mathematica
In[1]:= Put[x^2 + 1, "/tmp/mathilda_get.m"]; Get["/tmp/mathilda_get.m"]  (* read an expression back *)
In[2]:= << "/tmp/mathilda_get.m"  (* the short form *)
In[3]:= s = OpenWrite["/tmp/mathilda_get2.m"]; WriteString[s, "sq[n_] := n^2\ncube[n_] := n^3\nsq[2] + cube[2]\n"]; Close[s];
In[4]:= Get["/tmp/mathilda_get2.m"]  (* every expression is evaluated; the last value is returned *)
In[5]:= {sq[5], cube[5]}  (* the definitions stay *)
In[6]:= x = 3; Get["/tmp/mathilda_get.m"]  (* the file is evaluated now, so present values are used *)
In[7]:= Get[File["/tmp/mathilda_get2.m"]]  (* File wrappers are accepted *)
In[8]:= AppendTo[$Path, "/tmp"]; Get["mathilda_get2.m"]  (* a relative name is searched for along $Path *)
In[9]:= DumpSave["/tmp/mathilda_get.mx", sq]; ClearAll[sq]; Get["/tmp/mathilda_get.mx"]; sq[7]  (* a binary file of definitions *)
In[10]:= Put["/tmp/mathilda_get3.m"]; Get["/tmp/mathilda_get3.m"] === Null  (* an empty file gives Null *)
In[11]:= Quiet[Get["/tmp/mathilda_get_missing.m"]]  (* a file that cannot be found *)
```

### Notes

`Get["file"]` reads the expressions in a file, evaluates them in order, and returns the last
value. Each statement can take several lines; a statement ends with its line once its brackets
are closed.

- **Where it looks.** The name as given first, then, for a relative name, each directory of
  `$Path`. A context name such as `` "MyPackage`" `` is turned into a file name:
  `MyPackage.m`, `MyPackage/init.m` or `MyPackage/Kernel/init.m`. `Needs` does the same but
  loads a package only once.
- **Binary files.** MX files are recognised by their first bytes, whatever the extension. One
  made by `DumpSave` restores definitions; one made by `Export` gives the expression.
- **Errors.** A syntax error is reported and stops the reading; what came before has been
  evaluated. A missing file gives `Get::noopen` and `$Failed`.

Code in the file is run, so load only files you trust. To read data without evaluating it use
`Import`, `ReadString` or `ReadList` with a type such as `String`.
