### Worked examples

```mathematica
In[1]:= 1/0; $MessageList  (* the messages printed during this input *)
```

```mathematica
In[1]:= $MessageList  (* a new input starts with an empty list *)
```

```mathematica
In[1]:= Sqrt[-1, 2]; 1/0; $MessageList  (* in the order they were printed *)
```

```mathematica
In[1]:= Quiet[1/0]; $MessageList  (* a message silenced by Quiet is not listed *)
```

```mathematica
In[1]:= Off[Power::infy]; 1/0; $MessageList  (* nor is one switched off *)
```

```mathematica
In[1]:= On[Power::infy]; Head[First[(1/0; $MessageList)]]  (* each entry is HoldForm[sym::tag] *)
```

```mathematica
In[1]:= Block[{$MessageList = {}}, 1/0; Length[$MessageList]]  (* it is an ordinary variable, so Block scopes it *)
```

### Notes

- `$MessageList` lists the messages printed during the current input, each as `HoldForm[sym::tag]`, in order. The REPL and the pipe protocol reset it to `{}` at every new input. A `-file` script is a single input, so the list accumulates over the whole script.
- A message silenced by `Quiet` or switched off by `Off` is not listed. A message suppressed after its third printing in one calculation (`General::stop`) is still listed.
- Inside a `Dialog`, each dialog line has a fresh list, and the outer one is restored on exit.
- See also: `Message`, `Check`, `Quiet`, `Off`, `On`.
