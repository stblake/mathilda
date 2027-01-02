# $AllowInternet

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$AllowInternet`**

controls whether Mathilda may access the Internet. True by default.

<details>
<summary>Notes</summary>

While it is anything but True, Import of a URL gives Import::nfurl and $Failed without opening a connection (ImportString never opens one). Programs started with Run or RunProcess are not restricted.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= $AllowInternet = False;

In[2]:= Quiet[Import["https://example.com/a.txt"]]
Out[2]= $Failed
```

### Applications (7)

Access is allowed by default

```mathematica
In[3]:= $AllowInternet
Out[3]= True
```

Refused before any connection is opened

```mathematica
In[4]:= $AllowInternet = False; Quiet[Import["https://example.com/data.txt"]]
Out[4]= $Failed
```

The refusal is an ordinary message that Check can test for

```mathematica
In[5]:= Check[Import["https://example.com/data.txt"], "offline", Import::nfurl]
Out[5]= "offline"
```

Local files are not affected

```mathematica
In[6]:= Export["/tmp/mathilda_allowinternet.txt", "local"]; Import["/tmp/mathilda_allowinternet.txt"]
Out[6]= "local"
```

Block switches it off for one evaluation

```mathematica
In[7]:= $AllowInternet = True; Block[{$AllowInternet = False}, Quiet[Import["https://example.com/data.txt"]]]
Out[7]= $Failed
```

And the session's value is unchanged

```mathematica
In[8]:= $AllowInternet
Out[8]= True
```

ImportString treats the address as data and never fetches it

```mathematica
In[9]:= ImportString["https://example.com", "Text"]
Out[9]= "https://example.com"
```

## Implementation notes

**What it is.** An ordinary, assignable variable. `urlfetch_init` gives it the value `True`.

**Who reads it.** Only `url_internet_allowed` in `src/io/urlfetch.c`. It evaluates the symbol
each time a URL is about to be fetched and compares the result with `True`. There is no copy
in a C variable, so `Block[{$AllowInternet = False}, ...]` and `Clear` take effect at once.
`url_fetch`, called by `import_url` for `Import`, asks it before starting a transfer.

**Saved value.** `$AllowInternet` is one of the five entries of the `SETTINGS` table in
`src/settings.c`, so `InitializationValue` can save it. `settings_load` assigns the saved
value at startup. When the settings file mentions the name but holds no valid value for it,
`settings_load` sets `False` and reports `InitializationValue::nointernet`.

**Limits.** External programs are not restricted.

**Attributes:** none registered.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [Import](../../file-io/Import/), [$Failed](../../control-flow/$Failed/), [ImportString](../../file-io/ImportString/), [Run](../../file-io/Run/), [RunProcess](../../file-io/RunProcess/)

- Source: [`src/io/urlfetch.c`](https://github.com/stblake/mathilda/blob/main/src/io/urlfetch.c)
- Specification: [`docs/spec/builtins/file-io.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/file-io.md)

## Notes & additional examples

### Notes

`$AllowInternet` controls the one place where Mathilda itself uses the network: `Import` of a
URL. Only the value `True` allows it; with anything else `Import` gives the message
`Import::nfurl` and `$Failed`.

- To switch it off in every later session, save the setting with
  `InitializationValue[$AllowInternet] = False`. If the settings file is damaged and its
  value cannot be read, the next session starts with `False`.
- It is not a sandbox. Programs started with `Run` or `RunProcess` can still use the network,
  and code can set the variable back to `True`.
