### Worked examples

```mathematica
In[1]:= Attributes[Sin]  (* Builtin functions are protected *)
In[2]:= c = 299792458; Protect[c]  (* Protect sets the attribute and lists the names it changed *)
In[3]:= c = 3; c  (* The assignment is refused with a message, and the value stays *)
In[4]:= Unprotect[c]; c = 3; c  (* After Unprotect it can be changed *)
In[5]:= f[x_] := x + 1; SetAttributes[f, Protected]; Clear[f]; f[1]  (* Clear does not touch a protected symbol *)
```

### Notes

`Protected` is an attribute. Assignments to a symbol that has it, and attempts to clear it, are
refused with a message such as `Set::wrsym`. `Protect[s]` and `Unprotect[s]` set and remove
it. Protect the functions of a package when they are finished, so that a user cannot redefine
them by accident.

An expression such as `f[Sin[x_]] := ...` is a definition for `f` and is not affected by the
protection of `Sin`. The protection of a symbol does not prevent `Block` from giving it a
temporary value.
