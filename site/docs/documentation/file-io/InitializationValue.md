# InitializationValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InitializationValue[$name]`**

gives the value saved for the setting $name, or Missing\[...\] if there is none.

**`InitializationValue[$name] = value`**

saves the value $name has at the start of every later session.

**`InitializationValue[$name] =.`**

removes the saved value.

<details>
<summary>Notes</summary>

The settings are $AllowInternet, $AutoArrayPacking, $AutoCompilation, $MaxExtraPrecision and $RecursionLimit; a name can also be a string. They are kept in Kernel/settings.m of $UserBaseDirectory. The current session's value does not change.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= InitializationValue[$AllowInternet] = False
Out[1]= False

In[2]:= $AllowInternet
Out[2]= True
```

### Applications (10)

Nothing has been saved yet

```mathematica
In[3]:= InitializationValue[$RecursionLimit]
Out[3]= Missing["Nonexistent", "$RecursionLimit"]
```

Save a value for every later session

```mathematica
In[4]:= InitializationValue[$RecursionLimit] = 4096
Out[4]= 4096
```

Read the saved value back

```mathematica
In[5]:= InitializationValue[$RecursionLimit]
Out[5]= 4096
```

The running session keeps its own value

```mathematica
In[6]:= $RecursionLimit === 4096
Out[6]= False
```

The name can be given as a string

```mathematica
In[7]:= InitializationValue["$MaxExtraPrecision"] = 200; InitializationValue[$MaxExtraPrecision]
Out[7]= 200
```

The settings are kept as plain assignments

```mathematica
In[8]:= ReadList[FileNameJoin[{$UserBaseDirectory, "Kernel", "settings.m"}], String][[-2 ;;]]
Out[8]= {"$MaxExtraPrecision = 200;", "$RecursionLimit = 4096;"}
```

An invalid value is refused and the old one stays

```mathematica
In[9]:= InitializationValue[$RecursionLimit] = 5; InitializationValue[$RecursionLimit]
Out[9]= 4096
```

Only five variables can be saved

```mathematica
In[10]:= Quiet[InitializationValue[$Path]]
Out[10]= $Failed
```

Remove a saved value

```mathematica
In[11]:= InitializationValue[$RecursionLimit] =.; InitializationValue[$RecursionLimit]
Out[11]= Missing["Nonexistent", "$RecursionLimit"]
```

Removing it a second time fails

```mathematica
In[12]:= InitializationValue[$MaxExtraPrecision] =.; Quiet[InitializationValue[$MaxExtraPrecision] =.]
Out[12]= $Failed
```

## Algorithm

Mathilda — saved settings (see settings.h).

settings.m holds one `$name = value;` per line. It is written whole, to a temporary file that then replaces it, so a reader never sees half a file and a failed write leaves the old one. A file with anything else in it is not rewritten, since that would lose what someone put there by hand.

## Implementation notes

**Algorithm.** `builtin_initializationvalue` looks the name up in the static `SETTINGS` table
(`target_setting`), reads the settings file and returns the saved value, or
`Missing["Nonexistent", name]`. A name outside the table gives `InitializationValue::nosave`
and `$Failed`. Assignment and `=.` do not go through the builtin: `Set` in `src/eval.c` and
`Unset` in `src/core.c` recognise the left-hand side and call `settings_assign` and
`settings_unset`. `settings_assign` checks the value against the kind of the setting
(Boolean, recursion limit, precision) and reports `InitializationValue::badval` when it does
not fit.

`store` reads the whole file, changes one entry and writes all of them back. `write_settings`
writes a temporary file and renames it over the old one, so a failed write loses nothing.
`read_settings` parses one statement at a time without evaluating any. After a syntax error
it goes on at the next line, so one damaged statement does not hide the others.

At startup `settings_load` turns each saved value into an ordinary assignment. An entry whose
environment variable is set is skipped.

**Data structures.** `Saved`, one expression pointer for each of the five settings.

**Complexity / limits.** Each call reads the file again. `HoldFirst`, `Protected`; the hold
keeps `$RecursionLimit` from being replaced by its number.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [HoldFirst](../../expression-information/HoldFirst/), [Protected](../../expression-information/Protected/), [$AllowInternet](../../file-io/$AllowInternet/), [True](../../control-flow/True/), [False](../../control-flow/False/), [$AutoArrayPacking](../../packed-arrays/$AutoArrayPacking/), [$AutoCompilation](../../functional-programming/$AutoCompilation/), [$MaxExtraPrecision](../../arithmetic/$MaxExtraPrecision/)

- Source: [`src/settings.c`](https://github.com/stblake/mathilda/blob/main/src/settings.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)
- Tests: [`tests/test_settings.c`](https://github.com/stblake/mathilda/blob/main/tests/test_settings.c)

## Notes & additional examples

### Notes

The settings that can be saved, and the values each accepts:

| Setting | Accepted values |
|---|---|
| `$AllowInternet` | `True`, `False` |
| `$AutoArrayPacking` | `True`, `False` |
| `$AutoCompilation` | `True`, `False` |
| `$MaxExtraPrecision` | a non-negative integer or `Infinity` |
| `$RecursionLimit` | an integer that is at least 20 |

They are kept in `Kernel/settings.m` of `$UserBaseDirectory` and read at every start, before
your `init.m`. The file is rewritten on each change, so put your own code in `init.m`; a file
that contains anything but settings is left alone and reported with
`InitializationValue::badfile`. Two environment variables win over the saved value for one
run: `MATHILDA_NO_PACK` and `MATHILDA_NO_AUTOCOMPILE`.

To change the running session, assign the variable itself.
