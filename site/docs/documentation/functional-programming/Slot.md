# Slot

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

# or Slot\[n\] represents the n-th argument of a pure function; #0 is the pure function itself, for anonymous recursion. #name (Slot\["name"\], also #"str") is the value of key "name" in the association the function is applied to.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

One slot, and & to make the function

```mathematica
In[1]:= #^2 &[5]
Out[1]= 25
```

Slots are numbered; arguments without a slot are ignored

```mathematica
In[2]:= ({#2, #1} &)[a, b, c]
Out[2]= {b, a}
```

```mathematica
In[3]:= Map[# + 1 &, {1, 2, 3}]
Out[3]= {2, 3, 4}

In[4]:= Select[Range[20], Mod[#, 7] == 1 &]
Out[4]= {1, 8, 15}
```

A named slot takes an entry from an association

```mathematica
In[5]:= {#name, #"home town"} &[<|"name" -> "Ada", "home town" -> "London"|>]
Out[5]= {"Ada", "London"}
```

The slot #0 is the function itself, which allows recursion

```mathematica
In[6]:= If[# <= 1, 1, # #0[# - 1]] &[5]
Out[6]= 120
```

A slot belongs to the innermost & around it

```mathematica
In[7]:= Map[#^2 &, #] &[{1, 2, 3}]
Out[7]= {1, 4, 9}
```

But a slot inside a function with a named parameter belongs to the outer &

```mathematica
In[8]:= (Function[x, x + #] &)[10][1]
Out[8]= 11
```

The argument is evaluated before it is inserted

```mathematica
In[9]:= Hold[#] &[1 + 1]
Out[9]= Hold[2]
```

A missing argument issues Function::slotn

```mathematica
In[10]:= Quiet[Check[#2 &[a], "no second argument"]]
Out[10]= "no second argument"
```

```mathematica
In[11]:= {FullForm[# + #3 &], FullForm[#a &]}
Out[11]= {Function[Plus[Slot[1], Slot[3]]], Function[Slot["a"]]}
```

NHoldAll keeps N from turning the number of a slot into a real

```mathematica
In[12]:= Attributes[Slot]
Out[12]= {NHoldAll, Protected}
```

## Implementation notes

**What it is.** `Slot[n]` is a placeholder. `#` is read as `Slot[1]`, `#n` as `Slot[n]` and `#name` as `Slot["name"]`. On its own it stays unevaluated.

**What reads it.** `apply_pure_function` in `purefunc.c` calls `substitute_slots` on the body when a pure function is applied. The worker `slots_rec` copies the body and replaces

- `Slot[n]` by the n-th argument;
- `Slot[0]` by the function itself;
- `Slot["key"]` by the value with that key, if the first argument is an association.

A slot without an argument issues `Function::slotn` and stays. The worker does not enter a nested `Function` that uses slots too, because its slots are its own. It does enter one with named parameters. Parts of the body without slots are shared and not copied.

**Limits.** The body is not evaluated during the substitution. Attributes: `NHoldAll`, `Protected`.

**Attributes:** `NHoldAll`, `Protected`.

## References

- Source: [`src/purefunc.c`](https://github.com/stblake/mathilda/blob/main/src/purefunc.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_coefficient_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_coefficient_rules.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)

## Notes & additional examples

### Notes

- `#` or `#1` stands for the first argument of a pure function, `#n` for the n-th, and `#0` for the function.
- `#name` and `#"any string"` give the value with that key if the first argument is an association.
- `&` binds weakly: `# + 1 &` is the function `(# + 1) &`. In a rule such as `SameTest -> (# &)` parentheses are needed around the function.
- For nested functions that need both arguments use `Function[x, body]` for the outer one.
- Attributes: `NHoldAll`, `Protected`.
