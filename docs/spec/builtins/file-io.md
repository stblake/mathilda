# File I/O

Builtins implemented in `src/readwrite.c` (`Get`/`Put`/`PutAppend`), the `src/io/` stream layer — `src/io/read.c` (`Read`, the shared reading engine) and `src/io/streams.c` (`StringToStream`/`OpenRead`/`OpenWrite`/`OpenAppend`/`Close`/`Streams`/`StreamPosition`/`SetStreamPosition`/`Write`/`WriteString`, plus the inert `InputStream`/`OutputStream`/`File` objects) — `src/io/readlist.c` (`ReadList`), and `src/files.c` (`FileExistsQ`, `FileSize`, `FileExtension`, `FileBaseName`, `FileNameJoin`, `FileNameSplit`, `FilePrint`, `DirectoryName`, `FileNames`, `Directory`, `SetDirectory`, `ResetDirectory`, `DirectoryStack`, `Environment`, `ParentDirectory`, `FileNameTake`, `AbsoluteFileName`, `FileType`, `DirectoryQ`, `ToFileName`, `DeleteFile`, and the `$InputFileName` / `$HomeDirectory` / `$TemporaryDirectory` / `$BaseDirectory` / `$UserBaseDirectory` / `$PreferencesDirectory` / `$UserDocumentsDirectory` / `$PathnameSeparator` system variables).

## Get
Reads a sequence of Mathilda expressions from a file, evaluates each in order, and returns the value of the last one.
- `Get["filename"]`
- `Get["ctx`"]`: reads the file holding package `ctx`` (used by `Needs`).
- `<<file` / `<< "file"`: the shorthand form. The name is a file token, not an
  expression: letters, digits, `` !$*-./:?\_`~ `` and balanced `[...]`
  (`<<f[x]` is `Get["f[x]"]`), ended by whitespace, `;`, `,`, `)`, `]` or `}`;
  any other character right after it is a syntax error (`<<f+1`). `Get` binds
  tighter than any operator: `a<<f` is `Times[a, Get["f"]]`.

**Features**:
- `Protected`.
- **`$Path` search.** A relative file name that does not open as given is
  looked for under each directory of `$Path` in turn. A context name ``"A`B`"``
  is tried as `A/B.m`, `A/B.wl`, `A/B/init.m`, `A/B/init.wl`,
  `A/B/Kernel/init.m`, `A/B/Kernel/init.wl` under each `$Path` directory.
  Absolute paths are used as given.
- `$Path` is an ordinary assignable list of directory strings, default
  `{".", $UserBaseDirectory, $BaseDirectory}`, each base directory followed by
  its `Applications` folder (`AppendTo[$Path, "dir"]`). Non-string and empty entries are skipped.
- Returns `$Failed`, with `Get::noopen` (Quiet/Check-aware), if the file cannot
  be found or opened.
- **Syntax errors.** At a syntax error `Get` emits `Syntax::sntx` (with the
  offending text and its line number), stops reading, and returns `Null`.
  The statements before the error keep their effect. The message goes through
  the funnel, so `Quiet` and `Check` see it, and the parser's own diagnostics
  are not printed as well. The statement-splitting rules, including
  `lhs := rhs;/; cond` on one line, are in `docs/spec/operators.md`.
- Used by the REPL bootstrap to load `src/internal/init.m` (and the rules it pulls in).
- Files conventionally end with `.m`.

**Wave 4 G8.** A file is read one statement per line, as the reference reads it: a top-level line break after a complete expression ends the statement, so the lines `5` and `-3` are two statements (Get gives -3), not `5 - 3`. An incomplete line (open bracket, trailing operator) continues onto the next. `Get[File["f"]]` is accepted, and a directory is `Get::noopen` and `$Failed` (it used to read as an empty file).

## ReadList
Reads the objects contained in a file and returns them as a `List`, directed by a *read type* and modified by separator options. Unlike `Get`, the objects are **collected** (not just evaluated for their side effect), and non-expression types let a data file be read field by field.
- `ReadList["file"]` — read every remaining expression; equivalent to `ReadList["file", Expression]`.
- `ReadList["file", type]` — read objects of `type` until end of file → a flat list.
- `ReadList["file", {type_1, type_2, ...}]` — read one object of each type per pass, grouping each pass into a sublist, until end of file → a list of sublists.
- `ReadList["file", types, n]` — read only the first `n` objects (single type) or `n` passes (type list). A bignum `n` reads to end of file.

**Read types**:

| Type | Reads | Returns |
|------|-------|---------|
| `Byte` | one byte | integer code `0`–`255` |
| `Character` | one byte | a one-character string |
| `Word` | a run of non-separator characters | string |
| `Record` | characters up to a record separator | string |
| `String` | a line (up to a newline; a trailing `\r` is dropped) | string |
| `Number` | one word token | integer if it has no decimal point or exponent, otherwise a real |
| `Real` | one word token | always an approximate number |
| `Expression` | one complete top-level expression | the expression (evaluated, unless an enclosing structure such as `Hold` protects it) |

- `Number`/`Real` accept the C/Fortran scientific forms: `2.e5`, `2E5`, `1.5e-3`, and `2.*10^5` all denote `2×10^5`. `Real` always returns an approximate number; `Number` returns an integer only when the token has no explicit decimal point or exponent.

**Options** (trailing rules; the defaults are the single source of truth in `Options[ReadList]`, so `SetOptions[ReadList, ...]` works):
- `RecordSeparators -> {"\r\n", "\n", "\r"}` — the strings that terminate a `Record` (record separators also terminate a `Word`).
- `WordSeparators -> {" ", "\t"}` — the strings that separate `Word`/`Number`/`Real` tokens.
- `TokenWords -> {}` — strings always read as separate words even without surrounding separators (`TokenWords -> {"+"}` reads `a+b` as `{"a", "+", "b"}`).
- `NullRecords -> False` — when `True`, empty records between adjacent record separators are kept rather than skipped.
- `NullWords -> False` — when `True`, empty words between adjacent word separators are kept.

**Features**:
- `Protected`.
- `$Failed` (with a `ReadList::noopen` diagnostic) if the file cannot be opened.
- A malformed `Number`/`Real` token prints `ReadList::readn`, contributes `$Failed` in that position, and reading continues.
- When end of file is reached partway through a `{type_1, ...}` pass, the unread slots of that final pass are filled with `EndOfFile`.
- `ReadList` is a sequence of `Read` calls: it loops the shared reading engine (`src/io/read.c`) to end of file. It also accepts an open `InputStream` (reading from its current point and leaving it open); a named file that is not already open is opened and closed by `ReadList`.

#### Basic Examples

```mathematica
In[1]:= Put[2, 3, 5, 7, 11, "/tmp/mathilda_io_rl.txt"]  (* Put writes one expression per line *)

In[2]:= ReadList["/tmp/mathilda_io_rl.txt", Number]  (* every number into a flat list *)
Out[2]= {2, 3, 5, 7, 11}

In[3]:= ReadList["/tmp/mathilda_io_rl.txt"]  (* no type: every remaining expression *)
Out[3]= {2, 3, 5, 7, 11}

In[4]:= str = OpenWrite["/tmp/mathilda_io_rl2.txt"]; WriteString[str, "a 1\nb 2\nc 3\n"]; Close[str];

In[5]:= ReadList["/tmp/mathilda_io_rl2.txt", {Word, Number}]  (* one of each type per pass *)
Out[5]= {{"a", 1}, {"b", 2}, {"c", 3}}

In[6]:= str = OpenWrite["/tmp/mathilda_io_csv.txt"]; WriteString[str, "a,b,c\n"]; Close[str];

In[7]:= ReadList["/tmp/mathilda_io_csv.txt", Word, WordSeparators -> {","}]  (* comma-separated fields *)
Out[7]= {"a", "b", "c"}
```

**Wave 4 G8.** A malformed or incomplete expression is a `Syntax::sntx` message and the object `$Failed` (`ReadList[StringToStream["x+1\n1+"]]` is `{1 + x, $Failed}`), never a silent truncation. Expressions are line-ended as in Get. `Character` reads one UTF-8 character, not one byte.

## StringToStream
`StringToStream["string"]` opens an input stream that reads from a copy of the
string. The stream object is `InputStream["String", id]`.
- `Read`, `ReadList`, `ReadString`, `Skip`, `StreamPosition`,
  `SetStreamPosition` and `Close` work on it exactly as on a file stream.
  `Close` returns `"String"`.
- `Read[s, Hold[Expression]]` reads statements one at a time, unevaluated,
  which is how a loader can read a package header.
- A non-string argument emits `StringToStream::string` and gives `$Failed`.
- `Protected`.

## Skip
`Skip[stream, type]` reads and discards one object of the given type, exactly
as `Read` would read it, with the same separator options. `Skip[stream, type, n]`
skips `n` objects; a bignum `n` reads to the end of the stream. It returns `Null`, or `EndOfFile` if the stream ends first.
`Protected`.

## ReadString
Reads text from a file or an input stream.
- `ReadString["file"]`: the complete contents of a file. The file is read whole
  each time, and no stream is registered.
- `ReadString[stream]`: reads from the stream's current point to the end, and
  advances the stream.
- `ReadString[src, "term"]` or `ReadString[src, {"t1", ...}]`: reads up to, but
  not including, the first occurrence of a terminator. The terminator is left
  unread.

**Features**:
- `Protected`.
- The bytes are returned exactly as they are; CRLF line ends stay `"\r\n"`.
- At end of file the result is `EndOfFile`.
- A file that cannot be opened emits `OpenRead::noopen` and gives `$Failed`.
- Implemented in `src/io/read.c`.

## Read
Reads **one** object (or one nested type structure) from an input stream, advancing the stream's current point, so successive `Read` calls return successive objects. `Read` is the primitive that `ReadList` loops.
- `Read[stream]` — read one expression; equivalent to `Read[stream, Expression]`.
- `Read[stream, type]` — read one object of the given type.
- `Read[stream, {type_1, type_2, ...}]` — read one object of each type into a list.
- `Read[stream, structure]` — read into any nested type structure, filled by a depth-first traversal. The structure may use any head, so `Read[stream, {{Number, Number}, {Number, Number}}]` reads a 2×2 matrix and `Read[stream, Hold[Expression]]` reads an expression without evaluating it.

`stream` is an `InputStream` object (from `OpenRead`), a `"file"` string, or `File["file"]`. A named file that is not already open is opened and **left open**, so successive `Read["file", ...]` calls advance the same current point (finish with `Close["file"]`).

The read types and the `RecordSeparators`/`WordSeparators`/`TokenWords`/`NullRecords`/`NullWords` options are exactly those of `ReadList` (defaults in `Options[Read]`).

**Features**:
- `Protected`.
- Returns `EndOfFile` once past end of file. Within a partly-read `{type_1, ...}` structure, the unread trailing slots are filled with `EndOfFile`; a read that begins already at end of file returns a bare `EndOfFile`.
- Returns `$Failed` for a stream that is not open, or (with `Read::readn`) for a token that is not of the requested numeric type.
- `Read[]` is `Read::argt`; a source that is no stream or file name (`Read[123]`) is `General::stream`; a type that is no read type (`Read[s, Foo]`) is `Read::readf`. Each leaves the call unevaluated.
- `Number` / `Real` accept only a number **literal**: an optional sign, digits with an optional decimal point, and an optional exponent written `e`, `E`, `*^` or `*10^` (`-4`, `2.5`, `1.5e3`, `-2.*^-2`, `2.*10^5`, `.5`). The token is never evaluated, so `1/2`, `2^3` or `Print["x"]` in the file are each a `Read::readn` and `$Failed` — reading data does not run it.
- The `Expression` leaf is read **unevaluated** and the constructed result is then evaluated by the surrounding evaluator — so `Read[s, Expression]` evaluates while `Read[s, Hold[Expression]]` stays held.

#### Basic Examples

```mathematica
In[1]:= Put[10, 20, 30, "/tmp/mathilda_io_read.txt"]  (* a three-line data file *)

In[2]:= str = OpenRead["/tmp/mathilda_io_read.txt"]
Out[2]= InputStream["/tmp/mathilda_io_read.txt", 3]

In[3]:= Read[str, Number]
Out[3]= 10

In[4]:= Read[str, {Number, Number}]  (* read the next two numbers into a list *)
Out[4]= {20, 30}

In[5]:= Read[str, Number]  (* past the end of the file *)
Out[5]= EndOfFile

In[6]:= Close[str]
Out[6]= "/tmp/mathilda_io_read.txt"
```

```mathematica
In[1]:= str = OpenWrite["/tmp/mathilda_io_read2.txt"]; WriteString[str, "1 2\n3 4\nx + 1\n"]; Close[str];

In[2]:= ins = OpenRead["/tmp/mathilda_io_read2.txt"];

In[3]:= Read[ins, {{Number, Number}, {Number, Number}}]  (* a 2x2 matrix in one call *)
Out[3]= {{1, 2}, {3, 4}}

In[4]:= Read[ins, Hold[Expression]]  (* read the next expression without evaluating it *)
Out[4]= Hold[x + 1]

In[5]:= Close[ins]
Out[5]= "/tmp/mathilda_io_read2.txt"
```

**Wave 4 G8.** A syntax error is `Syntax::sntx` and `$Failed`, with the read point moved past the offending line; `EndOfFile` only at the true end of the data. A stream object resolves only when its id, its direction (`InputStream` / `OutputStream`) and its name all match an open stream.

## OpenRead / OpenWrite / OpenAppend
Open a file and return a stream object addressing a persistent current point.
- `OpenRead["file"]` / `OpenRead[File["file"]]` — open for reading; returns `InputStream["file", n]`.
- `OpenWrite["file"]` — open for writing, truncating the file; returns `OutputStream["file", n]`.
- `OpenAppend["file"]` — open for writing at the end of the file; returns `OutputStream["file", n]`.

- `OpenWrite[]` / `OpenAppend[]` — open a new file with a fresh name in `$TemporaryDirectory`.

**Features**:
- `Protected`. Return `$Failed` (with an `Open*::noopen` diagnostic) if the file cannot be opened; a directory is not a file (`OpenRead["."]` is `OpenRead::noopen`).
- A file specification that is not a non-empty string or `File["name"]` emits `Open*::fstr` and gives `$Failed`.
- The integer in the returned object is an internal handle into the stream registry; the object is inert and prints as itself.
- The registry is freed on `Close` or, for anything still open, at program exit (no leaks).
- Options: an output stream keeps `FormatType -> form` (the form `Write` renders in; `InputForm` by default, `OutputForm` (strings unquoted), `FortranForm` and `CForm` supported) and `PageWidth -> n` (78 by default; a `FortranForm` or `CForm` stream breaks a wider expression into continuation lines, see `FortranForm`). Other options (`CharacterEncoding`, ...) are accepted and ignored.

#### Basic Examples

```mathematica
In[1]:= str = OpenWrite["/tmp/mathilda_io_open.txt"]  (* OpenWrite truncates the file *)
Out[1]= OutputStream["/tmp/mathilda_io_open.txt", 3]

In[2]:= Write[str, x^2]

In[3]:= Close[str]
Out[3]= "/tmp/mathilda_io_open.txt"

In[4]:= app = OpenAppend["/tmp/mathilda_io_open.txt"]  (* OpenAppend keeps the prior contents *)
Out[4]= OutputStream["/tmp/mathilda_io_open.txt", 4]

In[5]:= Write[app, y^2]

In[6]:= Close[app]
Out[6]= "/tmp/mathilda_io_open.txt"

In[7]:= ins = OpenRead["/tmp/mathilda_io_open.txt"]
Out[7]= InputStream["/tmp/mathilda_io_open.txt", 5]

In[8]:= ReadList[ins]  (* both lines survive the append *)
Out[8]= {x^2, y^2}

In[9]:= Close[ins]
Out[9]= "/tmp/mathilda_io_open.txt"
```

## Close
Closes an open stream and returns its file name.
- `Close[stream]` — close an `InputStream`/`OutputStream` object.
- `Close["file"]` / `Close[File["file"]]` — close a stream opened for that file.

**Features**: `Protected`. Returns `$Failed` (with `Close::stream`) if the stream is not open.

#### Basic Examples

```mathematica
In[1]:= str = OpenWrite["/tmp/mathilda_io_close.txt"]
Out[1]= OutputStream["/tmp/mathilda_io_close.txt", 3]

In[2]:= Streams["/tmp/mathilda_io_close.txt"]  (* the stream is open *)
Out[2]= {OutputStream["/tmp/mathilda_io_close.txt", 3]}

In[3]:= Close[str]  (* Close returns the file name *)
Out[3]= "/tmp/mathilda_io_close.txt"

In[4]:= Streams["/tmp/mathilda_io_close.txt"]  (* and removes it from the registry *)
Out[4]= {}
```

**Wave 4 G8.** The stream object must match an open stream in id, direction and name: `Close[OutputStream["bogus", n]]` is `Close::stream` and `$Failed` and closes nothing, and an id beyond the machine-integer range names no stream (it used to be truncated onto stream 1). The same rule holds for Read, ReadList, Write, WriteString, StreamPosition and SetStreamPosition.

## Streams
Lists the currently open streams.
- `Streams[]` — all open `InputStream`/`OutputStream` objects.
- `Streams["file"]` — only the streams open for the named file.

**Features**: `Protected`. The standard streams `OutputStream["stdout", 1]` and
`OutputStream["stderr", 2]` are open from the start (so the streams a session
opens are numbered from 3). `Write`, `WriteString` and `Put` print through them,
and `Close` on one returns its name and leaves it open.

#### Basic Examples

```mathematica
In[1]:= a = OpenWrite["/tmp/mathilda_io_a.txt"]
Out[1]= OutputStream["/tmp/mathilda_io_a.txt", 3]

In[2]:= b = OpenWrite["/tmp/mathilda_io_b.txt"]
Out[2]= OutputStream["/tmp/mathilda_io_b.txt", 4]

In[3]:= Streams[]  (* all open streams, the standard ones first *)
Out[3]= {OutputStream["stdout", 1], OutputStream["stderr", 2], OutputStream["/tmp/mathilda_io_a.txt", 3], OutputStream["/tmp/mathilda_io_b.txt", 4]}

In[4]:= Streams["/tmp/mathilda_io_a.txt"]  (* just the streams for one file *)
Out[4]= {OutputStream["/tmp/mathilda_io_a.txt", 3]}

In[5]:= Close[a]
Out[5]= "/tmp/mathilda_io_a.txt"

In[6]:= Close[b]
Out[6]= "/tmp/mathilda_io_b.txt"
```

## StreamPosition / SetStreamPosition
Query and set the current point of a stream, as an integer byte offset.
- `StreamPosition[stream]` — the current position.
- `SetStreamPosition[stream, n]` — set the position to offset `n` (clamped into the file, on an output stream as on an input stream: a seek past the end never pads the file); returns the new position.
- `SetStreamPosition[stream, Infinity]` — move to the end of the stream.

**Features**: `Protected`. Return `$Failed` if the stream is not open.

#### Basic Examples

```mathematica
In[1]:= Put[100, 200, 300, "/tmp/mathilda_io_sp.txt"]  (* writes "100\n200\n300\n" *)

In[2]:= str = OpenRead["/tmp/mathilda_io_sp.txt"]
Out[2]= InputStream["/tmp/mathilda_io_sp.txt", 3]

In[3]:= Read[str, Number]
Out[3]= 100

In[4]:= StreamPosition[str]  (* byte offset after "100\n" *)
Out[4]= 4

In[5]:= SetStreamPosition[str, 0]  (* rewind to the start *)
Out[5]= 0

In[6]:= Read[str, Number]  (* the same first number again *)
Out[6]= 100

In[7]:= SetStreamPosition[str, Infinity]  (* jump to end of file: the byte length *)
Out[7]= 12

In[8]:= Close[str]
Out[8]= "/tmp/mathilda_io_sp.txt"
```

## Write / WriteString
Write to an output stream.
- `Write[stream, expr_1, expr_2, ...]` — write each expression in input form, then one newline.
- `WriteString[stream, str_1, ...]` — write the strings with no added quotes or newline; non-string arguments are written in input form.

`stream` may be an `OutputStream` object, a `"file"`, or `File["file"]`; a named file that is not already open is opened for writing (truncating) and left open.

The names `"stdout"` and `"stderr"` are the process's own output streams, not files: `WriteString["stdout", ...]` prints (alongside `Print`), `Write` there uses OutputForm (strings unquoted), and `Close` flushes them without closing.

**Features**:
- `Protected`. Return `$Failed` if the file cannot be opened.
- A first argument that is neither a stream nor a file name emits `General::stream` and leaves the call unevaluated.
- `Write` evaluates its expression arguments before writing (use `Hold[...]` to write an unevaluated form), and output is flushed after each call so it round-trips with `Read`/`ReadList`.

#### Basic Examples

```mathematica
In[1]:= str = OpenWrite["/tmp/mathilda_io_w.txt"]
Out[1]= OutputStream["/tmp/mathilda_io_w.txt", 3]

In[2]:= Write[str, 1 + 1]  (* Write evaluates, prints input form, adds a newline *)

In[3]:= Write[str, a + b]

In[4]:= WriteString[str, "done\n"]  (* WriteString writes raw text, no added newline *)

In[5]:= Close[str]
Out[5]= "/tmp/mathilda_io_w.txt"

In[6]:= ReadList["/tmp/mathilda_io_w.txt"]  (* 1 + 1 was evaluated to 2 before writing *)
Out[6]= {2, a + b, done}
```

```mathematica
In[1]:= str = OpenWrite["/tmp/mathilda_io_wh.txt"]; Write[str, Hold[2 + 2]]; Close[str];  (* Hold writes the unevaluated form *)

In[2]:= ReadList["/tmp/mathilda_io_wh.txt", String]
Out[2]= {"Hold[2 + 2]"}
```

## LoadModule
Loads an internal Mathilda source module, resolving its location independently of
the current working directory.
- `LoadModule["relpath"]` — `relpath` is relative to the source tree's
  `src/internal` directory (e.g. `"simp/FullSimplify.m"`).

**Features**:
- `Protected`. Returns `True` if the module was located and loaded (or had already
  been loaded), `False` otherwise.
- Resolution is independent of the current working directory and tries, in
  order: `$MATHILDA_HOME/<relpath>` (then `$MATHILDA_HOME/internal/<relpath>`, so
  pointing it at the directory *containing* `internal/` also works);
  `<exe_dir>/src/internal/<relpath>` and
  `<exe_dir>/../share/mathilda/internal/<relpath>` (relative to the running
  binary, so a relocated or installed executable still finds its modules);
  `$(PREFIX)/share/mathilda/internal/<relpath>` when built with a compile-time
  `MATHILDA_PREFIX`; and finally a CWD ladder (`src/internal/`,
  `../src/internal/`, `../../src/internal/`, `../../../src/internal/`). This
  works from the REPL (run at the repo root or from anywhere with the binary in
  place), from the test binaries (run from `tests/build/`), and from a binary
  copied to a `bin` directory with `MATHILDA_HOME` pointing at `src/internal`.
  The winning base directory is cached after the first successful lookup.
- Each module is loaded **at most once**, so repeated calls — and the lazy
  per-family loading used by [`FullSimplify`](simplification.md#fullsimplify) —
  never re-register rules.
- Generalises the bespoke fallback previously hard-coded for the CRC integral
  tables; `Get` (above) shares its file-reading core.

#### Basic Examples

```mathematica
In[1]:= LoadModule["simp/FullSimplify.m"]  (* load an internal module *)
Out[1]= True

In[2]:= LoadModule["simp/FullSimplify.m"]  (* already loaded: still True, not re-read *)
Out[2]= True

In[3]:= Quiet[LoadModule["no/such/module.m"]]  (* not found -> False *)
Out[3]= False
```

**Wave 4 G8.** A directory is not a module (`LoadModule::nofile`, False). The at-most-once memo is keyed by the normalised path, so `"simp//FullSimplify.m"` and `"./simp/FullSimplify.m"` name the module already loaded.

## Import
Reads a raster image file and returns an `Image`, or reads a text file.
- `Import["file"]` — decodes PNG, JPEG, BMP, GIF, TGA, PSD, HDR or PNM by content.
- `Import["file", "Image"]` — the same, stated explicitly.
- HDF5, netCDF, GRIB, Parquet and Matrix Market files — see **Import / Export:
  scientific array formats** below.
- CSV, TSV and XLSX files — see **Import: CSV, TSV and XLSX tables** below.
- `Import[File["file"], ...]` — the same as the string name.
- `Import["file.m"]`, also `.wl` or `Import["file", "Package"]` — evaluates the
  file as `Get` does and gives the last value.
- `Import["https://..."]`, `Import[URL["https://..."], ...]` — see **Import from a
  URL** below.
- A missing image file is `Import::nffil` and `$Failed`; one that does not decode is `Import::fmterr` and `$Failed`.

**Text formats.** These also accept the list form `{"Text"}`. A `.txt` file
with no format given imports as `"Text"`.

| Format | Result for a file containing `"a\r\nb\n\n"` |
|---|---|
| `"String"` | the contents byte for byte: `"a\r\nb\n\n"` |
| `"Text"` | the contents with CRLF and lone CR read as `"\n"`, less one trailing line break: `"a\nb\n"` |
| `"Lines"` | a list of lines (split at LF, CRLF or a lone CR), with leading and trailing empty lines dropped: `{"a", "b"}` |
| `"Words"` | a list of the white-space separated words: `{"a", "b"}` |
| `"Table"` | a list of rows, one per line, of the white-space separated fields: `{{"a"}, {"b"}, {}}` |

`"Plaintext"` is another name for `"Text"`. `{"Text", "Lines"}` is `"Lines"`, and
`{"Lines", n}` or `{"Words", n}` gives item `n` (negative: from the end);
`Import::noelem` when there is none. In a `"Table"`, a field that spells a number
is that number (`-3`, `1,000`, `$5`, `1.5e3`, `1.5d3`; more than 17 digits give
an arbitrary-precision number) and any other field is a string; `"a b"` in double
quotes is one field.

A file that cannot be read emits `Import::nffil` and gives `$Failed`.

**Features**:
- `Protected`.
- Samples are scaled by `1/255` into the unit interval, so the result is a `"Real"`
  image whatever the file's bit depth. The stored range of an image fixes what every
  downstream kernel's arithmetic means (see `ImageData`), and a range that depended on
  the file would make a Gaussian's scale depend on it too.
- The file's channel count is preserved: a grey file stays 1-channel and an RGBA file
  keeps its alpha. Forcing 3 channels would invent two for the first and silently
  discard transparency from the second.
- The result is packed and canonical — the same representation a filter produces, so an
  imported photograph needs no special-casing downstream.
- `$Failed` for a missing or malformed file. A path whose format is not handled at all
  stays unevaluated instead, which keeps `Import` from appearing to implement every
  format in existence.
- Decoding is by the vendored `stb_image` (public domain), so no system image library is
  a build requirement.

#### Basic Examples

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= Export["/tmp/mathilda_doc.png", img]
Out[2]= /tmp/mathilda_doc.png

In[3]:= Import["/tmp/mathilda_doc.png"]
Out[3]= -Image-

In[4]:= ImageDimensions[Import["/tmp/mathilda_doc.png"]]
Out[4]= {32, 24}

In[5]:= ImageType[Import["/tmp/mathilda_doc.png"]]
Out[5]= Real
```

#### Scope

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= ImageChannels[Import[Export["/tmp/mathilda_doc_g.png", Image[Table[N[i/16], {i, 1, 16}, {j, 1, 16}], "Real"]]]]
Out[1]= 1

In[2]:= ImageChannels[Import[Export["/tmp/mathilda_doc_a.png", Image[Table[{0.2, 0.4, 0.6, 0.8}, {i, 1, 8}, {j, 1, 8}], "Real"]]]]
Out[2]= 4

In[3]:= ImageDimensions[Import[Export["/tmp/mathilda_doc.jpg", img]]]
Out[3]= {32, 24}

In[4]:= ImageDimensions[Import[Export["/tmp/mathilda_doc.bmp", img]]]
Out[4]= {32, 24}

In[5]:= ImageDimensions[Import[Export["/tmp/mathilda_doc.tga", img]]]
Out[5]= {32, 24}

In[6]:= Import["/tmp/mathilda_doc_missing.png"]
Out[6]= $Failed
```

#### Properties & Relations

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= (* PNG is lossless, so a round trip is exact to within half a quantisation level *)
Max[Abs[Flatten[ImageData[Import[Export["/tmp/mathilda_doc.png", img]]] - ImageData[img]]]] <= 1/510. + 1.*^-12
Out[1]= True

In[2]:= (* an imported image is packed, like every filter's result *)
Head[Part[Import["/tmp/mathilda_doc.png"], 1]]
Out[2]= NDArray

In[3]:= (* JPEG is lossy: the same round trip is bounded, not exact *)
0 < Mean[Flatten[Abs[ImageData[Import[Export["/tmp/mathilda_doc.jpg", img]]] - ImageData[img]]]] < 0.1
Out[3]= True

In[4]:= (* a format nothing here claims stays unevaluated, which is not the same failure as a missing file *)
Head[Import["/tmp/mathilda_doc.xyz"]]
Out[4]= Import
```

#### Applications

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= (* filters compose with an imported image exactly as with a constructed one *)
ImageDimensions[GaussianFilter[Import["/tmp/mathilda_doc.png"], 2]]
Out[1]= {32, 24}

In[2]:= (* a pipeline written end to end: read, edge-detect, write *)
Export["/tmp/mathilda_doc_edges.png", EdgeDetect[Import["/tmp/mathilda_doc.png"]]]
Out[2]= /tmp/mathilda_doc_edges.png

In[3]:= ImageDimensions[Import["/tmp/mathilda_doc_edges.png"]]
Out[3]= {32, 24}
```

- `Import[file, "String"]` (and `"Text"`, `"Lines"`) keeps the bytes after a
  NUL: a 0 byte becomes the character U+0000 (held as C0 80, the strings'
  representation), so the string of a binary file is as long as the file. It
  used to end at the first NUL (8 characters of a 71-byte PNG).

### Import from a URL

- `Import["https://..."]` and `Import[URL["https://..."], ...]` download the file
  and import it exactly as a file of that name on disk. The schemes are `http`,
  `https`, `ftp` and `ftps`. All formats and elements work.
- **A URL ending in `.m` or `.wl` is executed**, as `Get` would execute the file:
  its definitions and contexts stay in the session. Import only code you trust;
  `Import[url, "Text"]` shows it without running it.
- The extension is that of the URL's path; a query (`?...`) is ignored. Without a
  known extension the format is told from the contents: images, HDF5, netCDF,
  GRIB, Parquet and Matrix Market files by their signatures, other text as
  `"Text"`. Unknown binary data gives `Import::infer` and `$Failed`.
- Text is taken to be UTF-8, whatever character set the server names.
- Redirects are followed (at most 20), only to `http`, `https`, `ftp` or `ftps`;
  from an `https` or `ftps` URL only to `https` or `ftps`, so a secure transfer
  is never downgraded. Spaces and non-ASCII characters in the URL are
  percent-encoded.
- Limits, chosen so that no legitimate large download is cut off by a total
  time limit: a file over **1 GiB** is refused; a connection must be made within
  **30 seconds**; a transfer slower than **1 byte per second for 60 seconds**
  (a stalled server) is abandoned. Each gives `Import::nfurl` with the reason.
- `Import::nfurl` and `$Failed` when the file cannot be retrieved. An HTTP error
  such as 404 is a failure: the server's error page is never imported. A user
  name and password in the URL (`https://user:pw@host/...`) are not shown in
  the message.
- The transfer is made by the `curl` program, which macOS and Windows 10 and later
  include and every Linux distribution packages. Without it: `Import::nocurl` and
  `$Failed`. The usual proxy variables (`https_proxy`, ...) apply; `~/.curlrc` is
  not read.
- Nothing is downloaded while `$AllowInternet` is `False` (below).
- `TimeConstrained` and Ctrl-C stop a download. The temporary file is deleted.

```
StringLength[Import["https://www.gutenberg.org/cache/epub/50591/pg50591.txt"]]     (* 66614 *)
Import["https://raw.githubusercontent.com/kkkmail/STM/refs/heads/master/STM.m"]    (* Null; loads STM` *)
```

## $AllowInternet
Controls whether Mathilda may access the Internet. The default is `True`.

- While it is `False`, or anything but `True`, `Import` of a URL gives `Import::nfurl`
  and `$Failed` without opening a connection. Files on disk and strings of data
  are imported as usual (`ImportString` never opens a connection).
- If `Kernel/settings.m` is damaged (a syntax error, an invalid value) and names
  `$AllowInternet` but no valid value of it can be read, the start fails closed:
  `$AllowInternet` is `False` for that session, with
  `InitializationValue::nointernet`. A syntax error skips only its own line.
- It has no attributes. Assign to it for the session, or use
  `Block[{$AllowInternet = False}, ...]` for one evaluation.
- `InitializationValue[$AllowInternet] = False` turns it off for later sessions.
- It is a setting, not a sandbox: programs started with `Run` or `RunProcess` are
  not restricted, and code can set it back to `True`.

```mathematica
In[1]:= $AllowInternet = False;

In[2]:= Quiet[Import["https://example.com/a.txt"]]
Out[2]= $Failed
```

## ImportString
Imports data from a string.
- `ImportString["data", "format"]` — the string as the contents of a file in that
  format: `"Text"`, `"String"`, `"Lines"`, `"Words"`, `"Table"`, `"Package"` (the
  string is evaluated), `"Image"`, `"MTX"`, `"HDF5"` and every other format and
  element of `Import`.
- `ImportString["data"]` — the format is told from the contents (below).
- The string is always the data. `ImportString` never retrieves anything:
  `ImportString["https://..."]` is that text (with or without a format such as
  `"String"` or `"Text"`); use `Import` for a URL. A first argument
  `URL["..."]` is not a string (below).

**Features**:
- `Protected`.
- With no format: images, HDF5, netCDF, GRIB, Parquet and Matrix Market data are
  recognised by their signatures. Text whose lines, two or more and with no blank
  line between them, all have the same number of white-space separated fields is a
  `"Table"`. Anything else is `"Text"`.
- Binary data may be a string from `Import[file, "String"]`, or have one character
  (code 0 to 255) per byte.
- Nothing in the string is evaluated unless the format `"Package"` is given;
  no format is ever inferred as `"Package"`.
- A first argument that is not a string gives `ImportString::string` and stays
  unevaluated. A format that `Import` does not have gives `Import::fmtnosup` and
  `$Failed`.

```mathematica
In[1]:= ImportString["1 2\n3 4.5"]
Out[1]= {{1, 2}, {3, 4.5}}

In[2]:= ImportString["one two\nthree", "Lines"]
Out[2]= {"one two", "three"}

In[3]:= ImportString["a = 3; a^2", "Package"]
Out[3]= 9
```

## Export
Writes an `Image` to a raster image file, or a `Graphics` object to an image file.
- `Export["file", image]` — the format comes from the file extension (PNG, JPEG, BMP, TGA).
- `Export["file", image, "PNG"]` — the format stated explicitly, for a name that does not
  carry one.
- `Export["file", plot]` where `plot` is the result of `Plot`, `ListPlot`, `Graphics`, …
  writes the graphic to **PDF, PNG, or JPEG** (again chosen from the extension, or stated
  as `"PDF"`/`"PNG"`/`"JPEG"`).
- `Export["file.txt", expr]` and `Export["file", expr, "Text" | "Lines" | "String"]` write
  text (see **Text export** below).
- Arrays to HDF5, netCDF, GRIB, Parquet and Matrix Market — see **Import / Export:
  scientific array formats** below.

**Features**:
- `Protected`.
- Returns the file name, so `Import[Export[f, img]]` is a round trip that can be written
  as a single expression.
- `File["file"]` is accepted as the name. A raster write that fails is `Export::noopen`
  and `$Failed`.
- Trailing options: `ImageSize -> w` (or `{w, h}`) resizes a raster image with
  `ImageResize` before it is written; other options are accepted and ignored.

**Text export**. Each format is the writing half of the `Import` format of the same name:

| Format | What is written |
|---|---|
| `"Text"` (the default for `.txt`) | a string as its characters; a list one element per line; any other expression in input form. The file ends in a line break. |
| `"Lines"` | a list, one element per line, each line terminated; a non-list is one line. A string element is written as its characters, any other in input form (`{"b"}` keeps its quotes). |
| `"String"` | a string byte for byte, with nothing added; a non-string in output form. |

- Round trips: `Import[Export[f, s, "Text"], "Text"] === s` for every string `s` with no
  CR in it (the final line break written is the one `Import "Text"` removes, so a string
  that itself ends in `"\n"` keeps it). `Import[Export[f, lines, "Lines"], "Lines"] ===
  lines` for a list of strings with no line breaks in them whose first and last elements
  are not `""`, since `Import "Lines"` drops leading and trailing empty lines.
  `Import[Export[f, s, "String"], "String"] === s` for every string.
- Bytes are written as they are (binary mode): no line-end translation on any platform.
- A directory that does not exist emits `Export::nodir` and gives `$Failed`; a file that
  cannot be opened or written emits `OpenWrite::noopen` and gives `$Failed`.
- A file name with no extension and no format stated emits `Export::infer` and gives
  `$Failed`. A format or extension nothing here writes stays unevaluated.

```mathematica
In[1]:= Export["/tmp/mathilda_doc.txt", "hello"]
Out[1]= /tmp/mathilda_doc.txt

In[2]:= Import["/tmp/mathilda_doc.txt"]
Out[2]= hello

In[3]:= Import[Export["/tmp/mathilda_doc.txt", {"a", "b"}, "Lines"], "Lines"]
Out[3]= {a, b}

In[4]:= Import[Export["/tmp/mathilda_doc.txt", x^2 + 1, "Text"], "Text"]
Out[4]= 1 + x^2

In[5]:= Export["/no/such/dir/f.txt", "x"]
Export::nodir: Directory /no/such/dir/ does not exist.
Out[5]= $Failed
```

**Graphics export**:
- **PDF** is a resolution-independent **vector** file written by a small built-in PDF
  emitter — no external library, no display, so it works headless and in every build. It
  walks the graphics primitives directly (`Line`, `Point`, `Polygon`, `Disk`/`Circle`,
  `Rectangle`, `Arrow`, `Text`) with the `RGBColor`/`GrayLevel`/`Hue`/`CMYKColor`,
  `Opacity`, `Thickness`/`AbsoluteThickness`, `PointSize`/`AbsolutePointSize`,
  `Dashing`/`AbsoluteDashing` (`Dashed`, `Dotted`, `DotDashed`) and `Directive`
  directives, each `{...}` list scoping the directives set inside it, and draws a framed
  set of axes with "nice" ticks and numeric labels. It honours `PlotStyle` (the style a
  single-curve `Plot`/`ListPlot`/`ParametricPlot` is drawn in), `Prolog`/`Epilog`,
  `PlotLabel`, `AxesLabel` and `PlotLegends` (a swatch-and-label legend to the right of the
  plot). Coordinates may be exact (`1/2`, `Pi/4`, `Sqrt[2]`): they are converted the same
  way the on-screen renderer converts them. Text uses the PDF base-14 Helvetica, so no font
  is embedded. This is the recommended format for print and for the book.
- In the PDF, `Text[s, pos, {ox, oy}]` aligns as the reference does (`{-1, 0}` puts the left
  end of `s` at `pos`, `{0, 0}` centres it, using the Helvetica advance widths), and
  `Text[Style[s, n | FontSize -> n | colour, ...], ...]` sets that string's size and
  colour. `Arrowheads[s]` fixes the arrowhead length at `s` times the plot width, and an
  arrow's shaft stops inside its head rather than poking past the point.
  `AspectRatio -> Automatic` maps x and y with one scale (the page height follows the
  data unless `ImageSize -> {w, h}` fixes both, in which case the picture is centred).
- **PNG** and **JPEG** render through the graphics backend into an offscreen buffer, so the
  file is pixel-identical to the on-screen plot (the same axes, ticks, labels and text).
  They therefore need graphics support compiled in (`USE_GRAPHICS`) **and** a usable GUI
  session; with none (a headless box, `ssh`, cron) they return `$Failed` gracefully rather
  than crashing, while PDF still works. "Usable" is decided by doing it: on macOS the first
  raster export of a session renders once in a spawned child process, because raylib can crash
  inside `InitWindow` when a window or GL context is unusable even where a GUI session exists.
  If that child fails, the export emits `Export::nogl` and returns `$Failed`; the answer is
  cached for the session. Resolution follows the `ImageSize` option: a width
  (default 800) with the height derived from the plot's `AspectRatio`, sized exactly as the
  on-screen window is, so an aspect-driven plot (`ArrayPlot`, `DensityPlot`, `ContourPlot`,
  …) fills its frame edge-to-edge instead of letterboxing inside a fixed canvas;
  `ImageSize -> {w, h}` pins both dimensions (then `AspectRatio` shapes the data inside that
  box). The pixels are encoded by the vendored `stb_image_write`, so JPEG output does not
  depend on which formats the Raylib build happens to support. Directive sizes mean the
  same thing in both formats: `Thickness`/`PointSize`/`Dashing` are fractions of the plot
  width and the `Absolute*` forms are printer's points (one pixel in a raster).
- A `Graphics3D` object (`Plot3D`, `ParametricPlot3D`, `ComplexPlot3D`, ...) exports to
  **PNG or JPEG** through the 3D renderer, with the same graphics-support/display
  requirement; it has no vector-PDF form (PDF of a 3D scene returns `$Failed`).
- Samples outside the unit interval are **clamped**, not wrapped. An unsharp mask
  legitimately overshoots and 8-bit output has nowhere to put the overshoot; wrapping
  would turn a bright highlight black, which reads as a bug in the filter rather than in
  the writer. `NaN` clamps to 0.
- JPEG is written at quality 90 — a documented constant rather than a silent one. Use PNG
  when the bytes must survive.
- An `Image3D` is declined (the expression stays unevaluated): a volume has no single
  raster, and quietly writing its middle slice would misreport what was exported.
- Writing is by the vendored `stb_image_write` (public domain).

#### Basic Examples

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= Export["/tmp/mathilda_doc_e.png", img]
Out[2]= /tmp/mathilda_doc_e.png

In[3]:= FileExistsQ["/tmp/mathilda_doc_e.png"]
Out[3]= True

In[4]:= ImageDimensions[Import["/tmp/mathilda_doc_e.png"]]
Out[4]= {32, 24}
```

#### Scope

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= Export["/tmp/mathilda_doc_e.jpg", img]
Out[1]= /tmp/mathilda_doc_e.jpg

In[2]:= Export["/tmp/mathilda_doc_e.bmp", img]
Out[2]= /tmp/mathilda_doc_e.bmp

In[3]:= Export["/tmp/mathilda_doc_e.tga", img]
Out[3]= /tmp/mathilda_doc_e.tga

In[4]:= (* a grey image writes a 1-channel file *)
ImageChannels[Import[Export["/tmp/mathilda_doc_eg.png", Image[Table[N[i/16], {i, 1, 16}, {j, 1, 16}], "Real"]]]]
Out[4]= 1
```

#### Options

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= (* the format may be stated rather than inferred, which is the only way to write a file with no extension *)
Export["/tmp/mathilda_doc_noext", img, "PNG"]
Out[1]= /tmp/mathilda_doc_noext

In[2]:= ImageDimensions[Import["/tmp/mathilda_doc_noext", "Image"]]
Out[2]= {32, 24}
```

#### Properties & Relations

```mathematica
In[1]:= img = Image[Table[{N[i/24], N[j/32], N[Mod[i + j, 8]]/8}, {i, 1, 24}, {j, 1, 32}], "Real"];

In[2]:= (* out-of-range samples clamp to the ends rather than wrapping *)
ImageData[Import[Export["/tmp/mathilda_doc_clamp.png", Image[{{2.0, -1.0}, {1.0, 0.0}}, "Real"]]]]
Out[1]= {{1.0, 0.0}, {1.0, 0.0}}

In[2]:= (* a volume is declined rather than silently reduced to a slice *)
Head[Export["/tmp/mathilda_doc_vol.png", Image3D[Table[0.5, {z, 1, 2}, {y, 1, 2}, {x, 1, 2}], "Real"]]]
Out[2]= Export
```

**Wave 4 G8.** Format names are case-insensitive (`"png"` is `"PNG"`). Tables export as `"CSV"` / `"TSV"` (a `.csv` / `.tsv` file; a list of lists one row per sublist, a CSV cell holding a comma or quote quoted), and an expression as `"Package"` (a `.m` / `.wl` file, in input form, read back by Get).

## Import / Export: scientific array formats

`Import` and `Export` read and write five array formats: **HDF5**, **netCDF**,
**GRIB** (editions 1 and 2), **Parquet** and **Matrix Market**. The code is in
`src/sciio/`; the design and its reasons are in
[`docs/design/scientific_io.md`](../../design/scientific_io.md).

| format | extensions | format name | library | build switch |
|---|---|---|---|---|
| HDF5 | `.h5 .hdf5 .he5` | `"HDF5"` | libhdf5 | `USE_HDF5` |
| netCDF | `.nc .nc4 .cdf` | `"NetCDF"` | libnetcdf | `USE_NETCDF` |
| GRIB | `.grib .grb .grib2 .grb2` | `"GRIB"` | ecCodes | `USE_ECCODES` |
| Parquet | `.parquet` | `"Parquet"` | none (native C99); snappy / zstd / zlib for codecs | `USE_SNAPPY`, `USE_ZSTD`, `USE_ZLIB` |
| Matrix Market | `.mtx .mm` | `"MTX"`, `"MatrixMarket"` | none (native C99) | always |

The format is chosen by an explicit name (`Import["f", "HDF5"]`,
`Import["f", {"HDF5", "Datasets", "/x"}]`, `Export["f", data, "HDF5"]`), else by
the extension. A general-purpose format named explicitly (`"Text"`, `"String"`,
`"Lines"`, ...) still reads or writes the bytes of a file with one of these
extensions. Every library is optional: a format whose library was not compiled in
stays recognised and gives `Import::nolib` / `Export::nolib` and `$Failed`.
`Import[f, "Elements"]` lists a format's elements.

### Common rules

**Bulk, packed, typed.** Numeric data goes between the file and a packed array in
one bulk transfer, never element by element. `Import` returns a packed array at
any size; `Export` writes straight from the buffer of a packed list or `NDArray`
and packs a plain `List` once first.

**Type map** (file type → memory), the names `"DataFormat"` and `"ColumnTypes"`
report:

| file type | in memory |
|---|---|
| `"Integer8"` ... `"Integer64"`, `"UnsignedInteger8"` ... `"UnsignedInteger32"` | exact `Integer`s (int64 buffer) |
| `"UnsignedInteger64"` | exact `Integer`s; past 2^63 an ordinary List with big `Integer`s |
| `"Real16"` (HDF5), `"Real32"` | single-precision buffer; the elements are the floats' exact values |
| `"Real64"` | double-precision buffer |
| `"ComplexReal32"`, `"ComplexReal64"` | complex buffers (HDF5/netCDF: the `{r, i}` compound) |
| `"Boolean"` | `True` / `False` (HDF5's boolean enum, netCDF's `dtype = "bool"` convention, Parquet `BOOLEAN`) |
| `"String"` | `String`s |

Only exact widenings happen on import; a type with no faithful in-memory form
(a long double, a compound that is not complex, an opaque type, ...) is declined
with `Import::h5type` / `Import::nctype` / `Import::pqunsup`. On export,
`"DataFormat" -> type` chooses the file type: integer narrowing is range-checked
(`Export::range`), real data is never written as integers (`Export::dtype`), and
`"Real32"` rounds -- a finite value past the single-precision range, which would
become Infinity, is `Export::range` too. A machine-precision real held as MPFR
(a subnormal) is written as its double; an arbitrary-precision number needs `N`
first.

**Shapes.** Rank 0 is a scalar. An array with a zero dimension is the nested
empty List (`"Dimensions"` still reports the stored shape). Everything is
row-major.

**Non-finite numbers.** A packed array holds finite numbers only, so an array
holding NaN or an infinity comes back as an ordinary List with `Indeterminate`,
`Infinity` and `-Infinity`; a complex element with an infinite part keeps its
direction (`I Infinity`, `DirectedInfinity[(1 - I)/Sqrt[2]]`, ...), or is
`ComplexInfinity` when its other part is NaN. On export these symbols are written
as NaN and ±inf. A NaN's payload is not kept (`Indeterminate` has none).

**Missing values**, option `"MissingValues"`:

| value | result |
|---|---|
| `Automatic` (default) | missing elements are `Missing[]`, in an ordinary List; with nothing missing the array stays packed |
| `None` | the stored values (netCDF fill values, the GRIB `missingValue` sentinel), packed |
| a machine number of the array's kind | written at missing elements; stays packed |
| anything else | that expression at missing elements |

Missing means: netCDF elements equal to `_FillValue` (or the type's default fill
when there is none and fill is on, bytes excepted), to `missing_value`, or
outside `valid_min` / `valid_max` / `valid_range` (integers compared exactly; a
NaN fill masks NaN); GRIB bitmap points; Parquet
nulls. HDF5 and Matrix Market have no missing values. On export `Missing[]` is a
netCDF fill value, a GRIB bitmap point, a Parquet null.

**`"ArrayType"`** -> `"Packed"` (default) | `"NDArray"` (the same buffer as a
visible `NDArray`, dtype kept: Real32 stays `float32`) | `"List"`.

**Part specs.** Wherever a hyperslab or row subset is taken, each axis takes a
`Part` spec: `i`, `-i` (the axis is dropped), `All`, `i ;; j`, `i ;; j ;; k`
(`k > 0`), or a list of indices. Trailing axes default to `All`. For HDF5 and
netCDF an index/range on every axis is one strided read of only those elements;
a list reads its bounding range and gathers.

**Safety.** Every size read from a file is checked before it sizes an allocation
(overflow-checked, within physical memory and any `MemoryConstrained`). Long
reads poll the interrupt, `TimeConstrained` and `MemoryConstrained` between
blocks. A corrupt or truncated file is `Import::fmterr` (or a format-specific
tag) and `$Failed`, never a partial array. Hostile sizes are bounded too: a
compressed Parquet page may not expand past what its values can need, a GRIB
message's value count must match its grid and data section, and an empty shape
such as `{10^11, 0}` (10^11 empty Lists) is checked against memory before it is
built.

**Export is atomic.** Export writes a temporary file beside the target and
renames it over the target only when the whole file is written: a failed,
interrupted or time-constrained Export leaves an existing file as it was and
never leaves a partial one. Symbolic links are followed, a read-only target is
refused, and the file keeps its permission bits. `OverwriteTarget -> "Append"`
(HDF5, netCDF) changes the file in place.

### HDF5

| element | value |
|---|---|
| default, `"Datasets"` | dataset paths (`"/x"`, `"/grp/y"`), depth first in name order |
| `{"Datasets", name, s1, ...}` | a dataset (a name may omit the leading `/`; an integer picks the k-th), or a hyperslab |
| `{"Datasets", {n1, n2, ...}}` | several datasets |
| `"Data"`, `{"Data", k \| name, s1, ...}` | `<\|path -> array\|>`; one dataset |
| `"Attributes"`, `{"Attributes", path}` | `<\|path -> <\|key -> value\|>\|>` for `"/"`, every group and dataset |
| `"Groups"`, `"Dimensions"`, `"DataFormat"`, `"DataEncoding"`, `"ChunkDimensions"`, `"Summary"` | per-dataset facts |

```mathematica
In[1]:= temp = Table[N[20 + i + j/10], {i, 3}, {j, 4}];
In[2]:= Export["/tmp/demo.h5", {"/temperature" -> temp, "/station/ids" -> {101, 102, 103}, "/station/names" -> {"north", "south", "east"}}, "Datasets"]
Out[2]= "/tmp/demo.h5"
In[3]:= Import["/tmp/demo.h5"]
Out[3]= {"/station/ids", "/station/names", "/temperature"}
In[4]:= Import["/tmp/demo.h5", "DataFormat"]
Out[4]= <|"/station/ids" -> "Integer64", "/station/names" -> "String", "/temperature" -> "Real64"|>
In[5]:= Import["/tmp/demo.h5", {"Datasets", "/temperature", 2 ;; 3, {1, 4}}]
Out[5]= {{22.1, 22.4}, {23.1, 23.4}}
In[6]:= Export["/tmp/demo2.h5", {"Datasets" -> {"/counts" -> Range[10]}, "Attributes" -> {"/counts" -> {"units" -> "events", "scale" -> 0.5}}, "DataFormat" -> {"/counts" -> "Integer16"}}, "Rules"]
Out[6]= "/tmp/demo2.h5"
In[7]:= Import["/tmp/demo2.h5", {"Attributes", "/counts"}]
Out[7]= <|"scale" -> 0.5, "units" -> "events"|>
```

The listing visits each group once, under the first path that reaches it (hard
links may form cycles); a dataset reads by any path HDF5 resolves. A dataset
compressed with a filter libhdf5 lacks (h5py's LZF, ...) names the filter in its
`Import::fmterr`.

Export forms: an array (written as `"/Dataset1"`); `{"/a" -> a, ...}`, an
`Association`, or a lone rule (intermediate groups are created); the `"Rules"`
form `{"Datasets" -> ..., "Attributes" -> {path -> {key -> value}}, "DataFormat" ->
{path -> type}, "DataEncoding" -> {path -> enc}, "ChunkDimensions" -> ...}`.
Attribute values are strings, numbers or numeric vectors.

Options: `"DataFormat"`; `CompressionLevel -> 0..9` (deflate); `"DataEncoding" ->
"GZIP" | "Shuffle" | "Fletcher32" | {...}`; `"ChunkDimensions" -> dims` (positive integers, one per axis; default
about 1 MiB, whole trailing axes first, whenever a filter is used);
`OverwriteTarget -> "Append"` adds datasets to an existing file, replacing one of
the same name. Complex data is written as h5py's `{r, i}` compound and Booleans as
its `FALSE`/`TRUE` enum, so h5py reads both natively. Strings are
variable-length UTF-8.

### netCDF

Reads every format libnetcdf reads (netCDF-4, the netCDF-4 classic model,
classic, 64-bit offset, CDF5); writes netCDF-4. Variables are datasets named by
path. Elements: the HDF5 ones (`"Datasets"`, `"Data"`, `"Attributes"` with `"/"`
for the global attributes, `"Dimensions"`, `"DataFormat"`, `"Groups"`,
`"Summary"`) plus `"DimensionNames"` (`<|path -> {names}|>`), `"NamedDimensions"`
(`<|name -> length|>`, group dimensions as `"/g/name"`), `"Version"` and
`"Metadata"`. A character variable is a String per its last axis
(`"DataFormat"` `"Character8"`).

```mathematica
In[1]:= Export["/tmp/demo.nc", {"Datasets" -> {"lat" -> {-10., 0., 10.}, "sst" -> {{15.1, Missing[]}, {27.3, 27.9}, {16.0, 15.5}}}, "DimensionNames" -> {"lat" -> {"lat"}, "sst" -> {"lat", "lon"}}, "Attributes" -> {"sst" -> {"units" -> "degC"}}}, "Rules"]
Out[1]= "/tmp/demo.nc"
In[2]:= Import["/tmp/demo.nc", "DimensionNames"]
Out[2]= <|"/lat" -> {"lat"}, "/sst" -> {"lat", "lon"}|>
In[3]:= Import["/tmp/demo.nc", {"Datasets", "sst"}]
Out[3]= {{15.1, Missing[]}, {27.3, 27.9}, {16.0, 15.5}}
In[4]:= Import["/tmp/demo.nc", {"Datasets", "sst"}, "MissingValues" -> -999.]
Out[4]= {{15.1, -999.0}, {27.3, 27.9}, {16.0, 15.5}}
```

Export takes the HDF5 forms plus `"DimensionNames" -> {path -> {names}}`, which is
how variables share a dimension (a coordinate variable and its data); unnamed axes
are `"<var>_dim<k>"`. Booleans are written as bytes with `dtype = "bool"`, complex
numbers as the `{r, i}` compound, `Missing[]` as the type's default fill value
(declared as `_FillValue`). Packed variables are read as stored;
`"ScaleOffset" -> True` applies `scale_factor` and `add_offset` (a Real64
result).

### GRIB

A GRIB file is a sequence of messages, each one field on one grid; messages are
streamed, so only one is in memory at a time and a selection skips the others
without decoding them.

| element | value |
|---|---|
| default, `"Datasets"` | the messages' parameter names (the `name` key) |
| `"Data"`, `{"Data", k}` | one field per message: an `Nj x Ni` matrix in the file's scanning order (rows normally north to south) on a grid with `Ni`, `Nj`; a vector on other grids (reduced Gaussian, unstructured, spectral). `k` is a part spec over messages |
| `"GeoPosition"`, `{"GeoPosition", k}` | `{latitudes, longitudes}`, each in the field's shape |
| `"Metadata"`, `{"Metadata", k}`, `{"Metadata", k, "key"}` | `shortName`, `name`, `units`, `paramId`, `typeOfLevel`, `level`, dates and times, the grid keys, `edition`, `centre`, `packingType`, `bitsPerValue`, `missingValue`, `numberOfMissing`, `numberOfValues`; or any ecCodes key by name |
| `"Dimensions"`, `"DataFormat"`, `"MessageCount"`, `"Summary"` | per-message shapes, `"Real64"`, the count, an overview |

```mathematica
In[1]:= field = Table[N[Sin[i/5] Cos[j/7]], {i, 19}, {j, 36}];
In[2]:= Export["/tmp/demo.grib2", field, "Metadata" -> <|"shortName" -> "2t"|>]
Out[2]= "/tmp/demo.grib2"
In[3]:= Import["/tmp/demo.grib2"]
Out[3]= {"2 metre temperature"}
In[4]:= Import["/tmp/demo.grib2", {"Data", 1}] === field
Out[4]= True
In[5]:= geo = Import["/tmp/demo.grib2", {"GeoPosition", 1}]; {geo[[1, 1, 1]], geo[[1, -1, 1]], geo[[2, 1, 1]], geo[[2, 1, -1]]}
Out[5]= {90.0, -90.0, 0.0, 350.0}
```

Export writes regular latitude/longitude fields: a matrix is one message, a list
of equal-sized matrices one message each. Options: `"Metadata" -> <|key ->
value|>` (any ecCodes key; or a list with one Association per message);
`"GeoPosition" -> {{lat1, lon1}, {lat2, lon2}}`, the first and last grid points
(default `{{90, 0}, {-90, 360 - 360/Ni}}`); `"Edition" -> 1 | 2` (default 2);
`"PackingType" -> "grid_ieee"` (default: exact, 32-bit for single-precision data,
64-bit otherwise) or `"grid_simple"` with `"BitsPerValue" -> n`, n from 1 to 32
(lossy, smaller); also `"grid_complex"`, `"grid_complex_spatial_differencing"`,
`"grid_second_order"`, `"grid_simple_log_preprocessing"`, and `"grid_jpeg"`,
`"grid_ccsds"`, `"grid_png"` where ecCodes has them. Option values are checked
before anything is written (`Export::optx`). `"GeoPosition"` latitudes lie in
[-90, 90], and a last longitude below the first runs west; `"Metadata"` may not
reshape the grid (`Export::gribkey`). `Missing[]` points are written through a
bitmap, and read back from the bitmap. `{"Data", k}` takes one message
selection (`Import::hslab` for more).

### Parquet

A native C99 reader and writer (no Arrow). Flat tables of numeric, Boolean and
string columns.

| element | value |
|---|---|
| default | `<\|column -> values\|>`, numeric columns packed |
| `"Data"`, `{"Data", rows}` | the rows (a packed matrix when every column has one numeric type); a row subset reads only the row groups it touches |
| `"Columns"`, `{"Columns", c}`, `{"Columns", c, rows}` | columns by name or index (or a list of them), optionally a row subset |
| `"ColumnLabels"`, `"ColumnTypes"`, `"Dimensions"`, `"RowGroupCount"` | names, type names, `{rows, columns}`, row groups |
| `"Metadata"`, `"Schema"`, `"Summary"` | key-value metadata; per-column physical/logical type, repetition, encodings, compression; an overview |

```mathematica
In[1]:= Export["/tmp/demo.parquet", <|"id" -> {1, 2, 3, 4}, "x" -> {0.5, 1.5, Missing[], 3.5}, "name" -> {"a", "b", "c", "d"}|>]
Out[1]= "/tmp/demo.parquet"
In[2]:= Import["/tmp/demo.parquet"]
Out[2]= <|"id" -> {1, 2, 3, 4}, "x" -> {0.5, 1.5, Missing[], 3.5}, "name" -> {"a", "b", "c", "d"}|>
In[3]:= Import["/tmp/demo.parquet", "ColumnTypes"]
Out[3]= {"Integer64", "Real64", "String"}
In[4]:= Import["/tmp/demo.parquet", {"Data", 2 ;; 3}]
Out[4]= {{2, 1.5, "b"}, {3, Missing[], "c"}}
In[5]:= Import["/tmp/demo.parquet", {"Columns", "x"}, "MissingValues" -> -1.]
Out[5]= {0.5, 1.5, -1.0, 3.5}
```

Read: physical types `BOOLEAN`, `INT32`, `INT64`, `FLOAT`, `DOUBLE`, `BYTE_ARRAY`
(UTF-8 strings; `ENUM` and `JSON` as strings too), with the integer logical
types (8/16/32/64-bit, signed or unsigned); `DATE`, `TIME` and `TIMESTAMP`
columns come back as their stored integers (`"Schema"` names the logical type).
Encodings `PLAIN`, `PLAIN_DICTIONARY` / `RLE_DICTIONARY`, `RLE` (levels,
Booleans), `BYTE_STREAM_SPLIT`, `DELTA_BINARY_PACKED`, `DELTA_LENGTH_BYTE_ARRAY`
and `DELTA_BYTE_ARRAY`; data pages V1 and V2; codecs uncompressed, Snappy, ZSTD
and GZIP (when compiled in). Row groups and columns decode in parallel, PLAIN
pages (compressed or not) straight into the column buffer. Declined with
`Import::pqunsup` (never misread): nested, group or repeated schemas, `INT96`,
`FIXED_LEN_BYTE_ARRAY` (so also UUID, FLOAT16 and fixed-length decimals), the
`DECIMAL` logical type, column data in external files, encrypted files, and
binary values containing a NUL byte; `Import::pqcodec` for LZ4, LZO, Brotli or a
codec not compiled in. An unsupported column fails only when its data is
requested; the labels, types, schema and other columns still read.

Export: an `Association` or list of `name -> column` (equal lengths), a matrix
(columns `"C1"`, `"C2"`, ...) or a vector (`"C1"`). Columns with `Missing[]` are
written `OPTIONAL` with nulls, others `REQUIRED`; strings are dictionary-encoded
unless that does not pay (`"Dictionary" -> False` turns it off). A list of
mixed-type rows is transposed into columns. Options: `CompressionMethod ->
"None"` (default) `| "Snappy" | "ZSTD" | "GZIP"`, `CompressionLevel -> n`,
`"RowGroupSize" -> n` (default 1048576 rows), `"DataFormat" -> type` or
`{column -> type}`, `"Metadata" -> <|key -> "value"|>` (the footer's key-value
metadata). Option values of the wrong kind, a `"DataFormat"` rule naming a
column that is not written, and a non-string `"Metadata"` value are
`Export::optx`. Complex columns are refused (`Export::dtype`); columns of different
lengths are `Export::pqlen`. Uncompressed numeric pages are written straight from
the column buffer.

### Matrix Market

| element | value |
|---|---|
| default, `"Data"` | a `SparseArray` (coordinate files) or a packed matrix (array files) |
| `"Comments"` | the comment lines, without the `%` |
| `"MatrixStructure"` | `"General"`, `"Symmetric"`, `"SkewSymmetric"`, `"Hermitian"` |
| `"DataFormat"`, `"Dimensions"`, `"NonzeroCount"`, `"Header"`, `"Summary"` | `"Real"`/`"Integer"`/`"Complex"`/`"Pattern"`, `{rows, cols}`, the entries stored, the banner, an overview |

```mathematica
In[1]:= s = SparseArray[{{1, 1} -> 2.5, {2, 3} -> -1., {3, 2} -> 4.}, {3, 4}];
In[2]:= Export["/tmp/demo.mtx", s, "Comments" -> {"a small example"}]
Out[2]= "/tmp/demo.mtx"
In[3]:= ReadString["/tmp/demo.mtx"]
Out[3]= "%%MatrixMarket matrix coordinate real general\n%a small example\n3 4 3\n1 1 2.5\n2 3 -1\n3 2 4\n"
In[4]:= sym = SparseArray[{{1, 1} -> 1, {2, 1} -> 7, {1, 2} -> 7, {3, 3} -> 2}, {3, 3}];
In[5]:= Export["/tmp/sym.mtx", sym]; ReadString["/tmp/sym.mtx"]
Out[5]= "%%MatrixMarket matrix coordinate integer symmetric\n3 3 3\n1 1 1\n2 1 7\n3 3 2\n"
In[6]:= Normal[Import["/tmp/sym.mtx"]]
Out[6]= {{1, 7, 0}, {7, 0, 0}, {0, 0, 2}}
In[7]:= Normal[Import["/tmp/sym.mtx", "MatrixStructure" -> "Stored"]]
Out[7]= {{1, 0, 0}, {7, 0, 0}, {0, 0, 2}}
```

Import: symmetric, skew-symmetric and Hermitian storage is expanded (mirrored,
negated, conjugated) unless `"MatrixStructure" -> "Stored"`; pattern entries are
the integer `1`; the **first** of duplicate coordinates wins, the rule
`SparseArray[{pos -> v, ...}]` itself applies, and `"DuplicateEntries" -> "Sum"`
adds them (what a finite-element assembler wants); explicit zeros are dropped
(a SparseArray never stores its background). The background is `0` for integer
and pattern files and `0.` for real and complex files, so `Normal` of a real file
is a packed matrix. The banner is case-insensitive; comments, blank lines, CRLF
and Fortran `D` exponents are accepted. A bad banner or size line, an index out
of range, an unparsable value, too few or too many entries, a nonzero diagonal
in skew-symmetric storage, or a complex diagonal in Hermitian storage is
`Import::mtxbad` naming the line, and `$Failed`.

Export: a `SparseArray` (background 0; rank 1 is written as an `n x 1` column)
writes coordinate format with the field from its values (exact numbers are written
as reals; an Integer past 64 bits is `Export::range`); a dense matrix writes array format, or coordinate with `"MatrixFormat"
-> "Coordinate"`. `"MatrixStructure" -> Automatic` (default) writes symmetric,
skew-symmetric or Hermitian storage when the matrix has that symmetry exactly;
`"General"` forces general storage; a structure that does not hold is
`Export::mtxsym`. `"Comments" -> {lines}`, `"DataFormat" -> "Pattern"`. Reals are
written in the shortest form that reads back to the same double, so a round trip
is exact.

Speed: the file is memory-mapped and parsed in parallel (an exact Clinger +
Eisel-Lemire decimal parser); a row-major file becomes the CSR buffers with no
reordering, other orders go through one stable counting sort; Export formats in
parallel with a Grisu2 shortest-digits printer. Against scipy.io (whose backend
is fast_matrix_market), reading 10^7 nonzeros takes 0.46× its time and writing
0.48× (see `benchmarks/281-scientific-io/`).

## MX: binary expression files

`Export["file.mx", expr]` writes any expression exactly, in a compact binary
format that is the same on every platform; `Import["file.mx"]` reads it back.
Packed lists stay packed, shared subexpressions stay shared, and values that
have no readable text form (`LinkedList`, `CompiledFunction`, ...) survive. The
format is Mathilda's own; other systems' `.mx` files are refused with
`Import::mxfmt`.

- `Export[file, expr, "MX"]` and `Import[file, "MX"]` name the format for a
  file with another extension.
- `Import[file, {"MX", "HeldExpression"}]` gives `HoldComplete[expr]`, without
  evaluating it; `Import[file, "Elements"]` lists the elements.
- `Get["file.mx"]` gives the expression as well. It knows the format by its
  first bytes, not by the extension.
- Options of `Export`, `DumpSave` and `BinarySerialize`: `CompressionMethod ->
  None` (default), `"ZLIB"` or `"ZSTD"`; `CompressionLevel -> Automatic` or an
  integer.
- A damaged file gives `::mxcor`, one from a newer version `::mxver`, and
  `$Failed`.

```mathematica
In[1]:= Export["/tmp/mathilda_data.mx", {x^2, N[Range[1000]], <|"a" -> 1|>}]
Out[1]= "/tmp/mathilda_data.mx"

In[2]:= Import["/tmp/mathilda_data.mx"][[3]]
Out[2]= <|"a" -> 1|>
```

Byte-level description: [`docs/design/mx_format.md`](../../design/mx_format.md).

## DumpSave

- `DumpSave["file.mx", symbol]` saves the definitions of a symbol: its values of
  every kind, attributes, options, default values, messages and usage.
- `` DumpSave["file.mx", "context`"] `` saves those of every symbol in a context.
- `DumpSave["file.mx", {spec1, spec2, ...}]` saves several symbols and contexts.
- `DumpSave["file.mx"]` saves every symbol defined in the session and gives `True`.

The other forms give the list of what was saved. `Get["file.mx"]` restores the
definitions and gives `Null`.

**Features**
- `HoldRest`, `Protected`.
- Restoring adds to existing definitions: a rule replaces one with the same
  left-hand side and leaves others. Clear the symbol first for an exact copy.
- A `Protected` symbol is restored; a `Locked` one is left alone with
  `Get::locked`.
- Restoring a context puts it on `$Packages` and `$ContextPath`. A package's
  private context is saved only when it is named too.
- Definitions the system itself made are not saved.

```mathematica
In[1]:= f[x_] := x^2; f[1] = 3; DumpSave["/tmp/mathilda_f.mx", f]
Out[1]= {f}

In[2]:= ClearAll[f]; Get["/tmp/mathilda_f.mx"]; {f[1], f[5]}
Out[2]= {3, 25}
```

## BinarySerialize / BinaryDeserialize

- `BinarySerialize[expr]` gives a `ByteArray` with the bytes an MX file of
  `expr` would have.
- `BinaryDeserialize[bytes]` gives the expression back.
- `BinaryDeserialize[bytes, h]` wraps `h` around it before it is evaluated.

**Features**
- `Protected`. `BinarySerialize` takes the options `CompressionMethod` and
  `CompressionLevel`.
- Data that is not valid gives a message and `$Failed`.

```mathematica
In[1]:= BinaryDeserialize[BinarySerialize[Unevaluated[1 + 1]], Hold]
Out[1]= Hold[1 + 1]
```

## Put
Writes one or more expressions to a file, replacing any prior contents.
- `expr >> "filename"` — shorthand for `Put[expr, "filename"]`.
- `expr >> filename` — bare-word filename, equivalent to `expr >> "filename"`. The bare name follows the same token rules as `<<file` (see `Get`): `x >> f[1]` writes to `"f[1]"`, and `x >> f+g` is a syntax error.
- `Put[expr, "filename"]`
- `Put[expr_1, expr_2, ..., expr_n, "filename"]` — writes the expressions one per line.
- `Put["filename"]` — creates an empty file (or truncates an existing one).

**Features**:
- `Protected`.
- The last argument must be a string; it is interpreted as a filename.
- Each `expr_i` is rendered with the standard printer (the same form used at the REPL) and followed by a single `\n`.
- Truncates the file before writing — preserves nothing from a prior `Put`/`PutAppend`.
- Returns `Null` on success and `$Failed` on I/O error.

**Parser notes**:
- `>>` has a low precedence (`30`) — below `Set`/`SetDelayed` (`40`) and above `CompoundExpression` (`10`). `a + b >> "f"` therefore parses as `Put[a + b, "f"]`.
- The bare-word filename accepts identifier characters plus `.`, `/`, `\`, `-`, `_`, `~`, and `$`.

**Wave 4 G8.** `Put[e, File["f"]]` and `PutAppend[e, File["f"]]` are accepted, and `::noopen` goes through the message funnel (Quiet silences it, Check sees it).

**Wave 5 G8.** The destination may be an open `OutputStream`: `Put[1 + x, s]` writes `1 + x` and a newline to the stream, which stays open. A closed stream is `Put::openx` and `$Failed`.

## PutAppend
Like `Put`, but appends to the file rather than truncating it.
- `expr >>> "filename"` — shorthand for `PutAppend[expr, "filename"]`.
- `expr >>> filename` — bare-word filename, equivalent to `expr >>> "filename"`.
- `PutAppend[expr, "filename"]`
- `PutAppend[expr_1, ..., expr_n, "filename"]`

**Features**:
- `Protected`.
- Creates the file if it does not exist; otherwise preserves prior contents and appends new lines.
- Returns `Null` on success and `$Failed` on I/O error.

**Example**:
```
FactorInteger[40320]      >>  "factorizations"
FactorInteger[479001600]  >>> "factorizations"
Get["factorizations"]     (* {{2, 10}, {3, 5}, {5, 2}, {7, 1}, {11, 1}} *)
```

## FileExistsQ
Tests for the existence of a filesystem object at the given path.
- `FileExistsQ["name"]` — `True` if anything (file, directory, symlink, FIFO, socket, device, ...) exists at `"name"`, `False` otherwise. `File["name"]` is accepted, and a leading `~` is the home directory.

**Features**:
- `Protected`.
- `"name"` is interpreted relative to the current working directory. `$Path` is not searched.
- Implemented with `lstat()`, so dangling symlinks count as existing.
- Leaves the call unevaluated when given the wrong arity, a symbolic argument, or any non-string atom.

## FileSize
Gives the size of a file, in bytes, as an integer.
- `FileSize["name"]` — number of bytes in the file `"name"`, as an `Integer` (not a `Quantity`).

**Features**:
- `Protected`.
- `"name"` is interpreted relative to the current working directory. `$Path` is not searched.
- Implemented with `stat()`, so symbolic links are followed and the target file's size is reported.
- Returns `$Failed` and prints a `FileSize::nffil` message when the file cannot be found. The message respects `Quiet[]` and is visible to `Check[]`.
- `File["name"]` (and a leading `~`) is accepted.
- Leaves the call unevaluated when given the wrong arity, a symbolic argument, or any non-string atom.

#### Basic Examples

```mathematica
In[1]:= Put[2, 3, 5, 7, 11, "/tmp/mathilda_io_fs.txt"]  (* writes "2\n3\n5\n7\n11\n" = 11 bytes *)

In[2]:= FileSize["/tmp/mathilda_io_fs.txt"]
Out[2]= 11

In[3]:= Head[FileSize["/tmp/mathilda_io_fs.txt"]]  (* a plain Integer, not a Quantity *)
Out[3]= Integer

In[4]:= Quiet[FileSize["/tmp/mathilda_no_such_file_xyz"]]  (* missing file -> $Failed *)
Out[4]= $Failed
```

## FileExtension
Returns the trailing file extension of a path's leaf component.
- `FileExtension["name"]` — substring after the last `.` in the leaf, with no leading dot.

**Features**:
- `Protected`.
- Pure string operation — does not touch the filesystem.
- Returns `""` when the leaf has no extension, when it ends with `.`, when the leaf has only a leading `.` (e.g. `".bashrc"`), or when the path has the form of a directory (ends with `/`).
- Always ignores everything up to and including the final `/`.
- `File["name"]` is the same name as `"name"`.

## FileBaseName
Returns the leaf component of a path with its trailing extension removed.
- `FileBaseName["name"]` — leaf minus the suffix that `FileExtension` would return (and minus the separating `.`).

**Features**:
- `Protected`.
- Pure string operation — does not touch the filesystem.
- Drops everything up to and including the final `/`.
- Only the last extension is split off: `FileBaseName["file.tar.gz"]` is `"file.tar"`.
- When the leaf has no extension, the leaf is returned verbatim (including trailing `.` or leading `.`).
- `File["name"]` is the same name as `"name"`.

**Example**:
```
FileExtension["report.tar.gz"]   (* "gz" *)
FileBaseName["report.tar.gz"]    (* "report.tar" *)
FileExtension["/etc/.bashrc"]    (* "" *)
FileBaseName["/etc/.bashrc"]     (* ".bashrc" *)
```

## DirectoryName

- `OperatingSystem -> "Windows" | "Unix" | "MacOSX"` selects the separator convention; under `"Windows"` a backslash separates too (audit DirectoryName#2).
Returns the directory portion of a path, including its final separator.
- `DirectoryName["name"]`: everything up to and including the last separator.
- `DirectoryName["name", n]`: goes up `n` levels (`n` a positive machine integer).

**Features**:
- `Protected`.
- Pure string operation; it does not touch the filesystem.
- Runs of separators are collapsed first, and a trailing separator names a
  directory: `DirectoryName["/a/b/"]` is `"/a/"`.
- `""` when there is no directory portion (`"c.txt"`, `"/"`, or more levels than the path has).
- `DirectoryName::string` for a non-string, `DirectoryName::intpm` for a bad `n`,
  and `DirectoryName::argt` for a count other than 1 or 2. Each leaves the call
  unevaluated. `File["name"]` is the same name as `"name"` (the result is a string).
- `\` is also a separator on Windows.

**Example**:
```
DirectoryName["/a/b/c.txt"]      (* "/a/b/" *)
DirectoryName["/a/b/c.txt", 2]   (* "/a/" *)
DirectoryName["c.txt"]           (* "" *)
DirectoryName[$InputFileName]    (* the running script's directory *)
```

## ParentDirectory
The parent of an existing directory, as an absolute canonical path.
- `ParentDirectory[]`: the parent of the working directory.
- `ParentDirectory["dir"]`: the parent of `dir`. A relative `dir` is resolved
  against the working directory, and symbolic links and `..` are resolved.
- `ParentDirectory["dir", n]`: goes `n` levels up. The root is its own parent.

**Features**:
- `Protected`.
- A path that is not an existing directory emits `ParentDirectory::dirnex` and
  leaves the call unevaluated. `File["dir"]` is accepted. This differs from `DirectoryName`, which is a
  pure string operation.

## FileNameTake
Selects components of a file name, as `FileNameSplit` gives them, and rejoins them.

| Call | Result for `"/a/b/c.txt"` |
|---|---|
| `FileNameTake[name]` | `"c.txt"` (the last component) |
| `FileNameTake[name, n]` / `-n` | first / last `n`: `2` → `"/a"`, `-2` → `"b/c.txt"` |
| `FileNameTake[name, {k}]` | the `k`-th: `{2}` → `"a"`, `{1}` → `"/"` |
| `FileNameTake[name, {m, n}]` | `{2, 3}` → `"a/b"` |

- An `n` larger than the number of components takes them all.
- `0`, or an index `{k}` out of range, gives `""`.
- Any other spec emits `FileNameTake::seqso`.
- `File["name"]` is the same name as `"name"`.
- `Protected`.

## AbsoluteFileName
`AbsoluteFileName["name"]` gives the absolute canonical path of an existing file
or directory. A missing one emits `AbsoluteFileName::fdnfnd` and gives
`$Failed`. `Protected`.

**Wave 4 G8.** `File["name"]` (and a leading `~`) is accepted.

## FileType
`FileType["name"]` gives `File`, `Directory`, or `None` if nothing exists at
`name`. Symbolic links are followed; `File["name"]` and a leading `~` are
accepted. Any other argument emits `FileType::badfile`. `Protected`.

## DirectoryQ
`DirectoryQ["name"]` gives `True` if `name` is an existing directory (links
followed; `File["name"]` and a leading `~` accepted), and `False` otherwise --
including for a file, `""`, a list, or any non-string argument. A wrong
argument count emits `DirectoryQ::argx` and leaves the call unevaluated.
`Protected`.

## ToFileName
The legacy file-name builder, superseded by `FileNameJoin`.
- `ToFileName[{"dir1", ...}, "name"]` gives `"dir1/.../name"`.
- `ToFileName[dirs]` gives the directory with a trailing separator:
  `ToFileName[{"a", "b"}]` is `"a/b/"`.
- `dirs` may be a single string.
- Doubled separators are collapsed at every join (`{"a/", "b"}` gives `"a/b/"`,
  `ToFileName["a", "/c"]` gives `"a/c"`, `{"/a/", "/b/"}, "c"` gives `"/a/b/c"`),
  and empty pieces are skipped.
- `Protected`.

## DeleteFile
`DeleteFile["file"]` or `DeleteFile[{"file1", ...}]` deletes files and returns `Null`.
- A missing file emits `DeleteFile::fdnfnd`, and a directory emits
  `DeleteFile::fdir`. In either case the result is `$Failed`, and the other
  files of a list are still deleted.
- `Protected`.

**Wave 4 G8.** `File["name"]` (and a leading `~`) is accepted, alone or in a list.

## FileNames
Lists files by name pattern.
- `FileNames[]`: every entry in the working directory.
- `FileNames[forms]`: entries whose names match `forms`.
- `FileNames[forms, dirs]`: searches the directory, or list of directories, `dirs`.
- `FileNames[forms, dirs, n]`: also searches subdirectories down to depth `n`
  (a non-negative integer or `Infinity`; a bignum depth is unlimited).

**Features**:
- `Protected`. Option `IgnoreCase -> Automatic`, which is case-insensitive on
  macOS and Windows and case-sensitive elsewhere. `True` or `False` overrides it.
- `forms` is a string pattern (`"*.m"`, with `*` and `@`), a `StringExpression`,
  a `RegularExpression`, or a list of these. It is matched against each
  entry's name.
- A string form containing a separator moves its directory part onto the
  search directory: `FileNames["sub/*.m"]` is `{"sub/d.m"}`.
- With `dirs` given, each name carries its directory (`"sub/d.m"`, `"./a.m"`).
  Without `dirs`, names are bare.
- Hidden files and directories count as entries. Subdirectories are found with
  `lstat`, so a symlinked directory is listed but not followed.
- The result is canonically sorted with duplicates removed. A missing
  directory contributes nothing.
- Depth `0` follows WL: `dirs` is ignored and the working directory is listed.
  A negative depth emits `FileNames::innf` and leaves the call unevaluated.
- Needs the PCRE2 string-pattern engine, like `StringMatchQ`.

**Example**:
```
FileNames["*.m", "src/internal"]
FileNames["*.m", ".", Infinity]       (* recursive *)
FileNames[{"*.c", "*.h"}, "src"]
```

## Directory / SetDirectory / ResetDirectory / DirectoryStack
The working directory and a stack of the ones left behind.
- `Directory[]`: the current working directory, as an absolute path.
- `SetDirectory["dir"]`: makes `dir` the working directory, pushes the previous
  one onto the stack, and returns the new directory in canonical form
  (`SetDirectory["./a/../a/"]` gives `".../a"`).
- `SetDirectory[]`: goes to `$HomeDirectory`.
- `ResetDirectory[]`: pops the stack and returns to that directory.
- `DirectoryStack[]`: the stack, most recent first. Arguments are ignored, as in WL.

**Features**:
- All `Protected`.
- Relative paths everywhere (`FileNames`, `Get`, `OpenRead`, ...) resolve
  against the current directory.
- If `dir` is missing or is not a directory, `SetDirectory::cdir` is emitted and
  the result is `$Failed`. A non-string argument emits `SetDirectory::badfile`
  and leaves the call unevaluated. In both cases the stack is unchanged.
- `ResetDirectory[]` on an empty stack emits `ResetDirectory::dtop` and returns
  the current directory.
- `getcwd`/`chdir` (`_getcwd`/`_chdir` on Windows).

```
SetDirectory["src"]; FileNames["*.c"]; ResetDirectory[]
```

**Wave 4 G8.** `SetDirectory[File["dir"]]` is accepted.

## $HomeDirectory
Your "home" directory, as the full name of the directory as a string; on
multi-user systems, the main directory of the current user. It is read from
`HOME` at startup; on Windows from `USERPROFILE`, or else `HOMEDRIVE` +
`HOMEPATH`. `Protected`.

```
$HomeDirectory   (* "/Users/user" *)
```

## $InstallationDirectory
The top-level directory in which the Mathilda installation resides, as the full
(absolute, symlink-resolved) name of the directory as a string. Implemented in
`src/loadmodule.c` (`mathilda_installation_directory`) and fixed at startup.
It is read off the directory that actually serves the bootstrap `init.m`, so it
always names the tree the running process uses, whatever the current directory
or `$MATHILDA_HOME`:
- `<root>/src/internal/` → `<root>` (a binary run from its source tree);
- `<prefix>/share/mathilda/internal/` → `<prefix>` (an installed build);
- `<dir>/internal/` → `<dir>`; with nothing resolvable, the executable's directory.

`Protected`.

```
$InstallationDirectory   (* "/Users/user/Mathilda_dev/Mathilda" *)
```

## Environment
The value of an operating-system environment variable.
- `Environment["var"]`: the value of `var` as a string, or `$Failed` if it is not set.

**Features**:
- `Protected`.
- A non-string argument emits `Environment::string` and leaves the call
  unevaluated. A wrong argument count emits `Environment::argx`.
- A name that is empty or contains `=` names no variable: `$Failed`
  (`Environment["HOME="]` is not the value of `HOME`).

```
Environment["HOME"]          (* "/Users/..." *)
Environment["NO_SUCH_VAR"]   (* $Failed *)
```

## Run
Runs a command in the operating system's shell.
- `Run["command"]`: runs `command` and returns its exit status, `0` for success.
- `Run[e1, e2, ...]`: runs the `OutputForm` of the `ei`, separated by spaces.

**Features**:
- `Protected`.
- The command shares Mathilda's terminal: what it prints is displayed, not
  returned, and it can read from the terminal. Use `RunProcess` to capture output.
- The status is the one the system call reports, as in the reference. On Linux
  and macOS exit code `n` is `256 n`, so `Run["exit 1"]` is `256`; a command that
  the shell cannot find is `32512` (`256*127`); a shell killed by signal `n`
  gives `n`. On Windows it is the exit code itself.
- Shell syntax works: pipes, redirection, `*`, `$VAR`. Text pasted into a command
  is therefore interpreted too; pass untrusted text to `RunProcess` as an argument.
- Under a front end (the pipe protocol) the command reads an empty standard input.
- `Run` waits for the command. `TimeConstrained` does not interrupt it (nor does
  it in the reference); it does interrupt `RunProcess`.
- No argument at all emits `Run::argm`.

```
Run["exit 0"]                       (* 0 *)
Run["exit 1"]                       (* 256 *)
Run["echo testing >> log.txt"]      (* 0; appends a line to log.txt *)
```

## RunProcess
Runs an external program and captures what it returns.
- `RunProcess["prog"]`: runs `prog`, waits for it to finish, and gives
  `<|"ExitCode" -> n, "StandardOutput" -> "...", "StandardError" -> "..."|>`.
- `RunProcess[{"prog", arg1, arg2, ...}]`: passes command-line arguments. An
  argument that is not a string is given in `OutputForm`.
- `RunProcess[cmd, "prop"]`: only `"ExitCode"`, `"StandardOutput"` or
  `"StandardError"`. `All` gives the whole association.
- `RunProcess[cmd, prop, input]`: feeds `input` (its `OutputForm`, if not a string)
  to the program's standard input.

| Option | Default | |
|---|---|---|
| `ProcessDirectory` | `Inherited` | the program's working directory: a string or `File["dir"]` |
| `ProcessEnvironment` | `Inherited` | the program's environment: an association, or list of rules, between strings |

**Features**:
- `Protected`. The reference also has `ReadProtected`, which no Mathilda builtin carries.
- The program is started directly, **not through a shell**: `*`, `~`, `|`, `>` and
  `$VAR` are ordinary characters, and arguments need no quoting. For shell syntax
  run the shell itself: `RunProcess[{"sh", "-c", "ls *.m | wc -l"}]`.
- Arguments go in the list. `RunProcess["echo hi"]` looks for a program called
  `echo hi`, emits `RunProcess::pnfds` and gives `$Failed`.
- `ProcessEnvironment` replaces the environment outright, `PATH` included, and the
  program is searched on the new `PATH`. Give a full path, or a `"PATH"` entry.
- A program killed by signal `n` has exit code `128 + n`.
- Output is returned as is, final newline included; `StringTrim` removes it.
- Failures give `$Failed` and a message: `RunProcess::pnfd` (no such program, or
  not executable), `RunProcess::nodir` (no such directory), `RunProcess::invldenv`
  (bad environment), `RunProcess::invsys1` (the first list element is not a name).
  A program that runs and fails is not a failure: look at `"ExitCode"`.
- `TimeConstrained` and Ctrl-C kill the program. Processes that it started itself
  are not tracked.
- Not available on Windows: `RunProcess::nosup` and `$Failed`.
- **Differences from the reference** (Wolfram 16.0). Without `input`, the program
  reads an empty standard input; there the input stays open, and
  `RunProcess["cat"]` never returns. An unknown property name leaves the call
  unevaluated (after the same `optvp` message) instead of giving `Null`, and an
  unknown option does too. Output is read as UTF-8, not as Latin-1.

```
RunProcess[{"echo", "hello"}]
(* <|"ExitCode" -> 0, "StandardOutput" -> "hello\n", "StandardError" -> ""|> *)
RunProcess[{"sh", "-c", "exit 3"}, "ExitCode"]                          (* 3 *)
RunProcess[{"tr", "a-z", "A-Z"}, "StandardOutput", "shout"]             (* "SHOUT" *)
RunProcess["pwd", "StandardOutput", ProcessDirectory -> "/"]            (* "/\n" *)
RunProcess[{"/bin/sh", "-c", "echo $GREETING"}, "StandardOutput",
           ProcessEnvironment -> <|"GREETING" -> "hi"|>]                (* "hi\n" *)
RunProcess["no-such-program"]                       (* RunProcess::pnfd; $Failed *)
```

## $TemporaryDirectory
The directory for temporary files: `TMPDIR`, else (Windows) `TEMP` or `TMP`,
else `/tmp`. A trailing separator is dropped, so
`FileNameJoin[{$TemporaryDirectory, "f"}]` never doubles it. `Protected`.

## $BaseDirectory
The base directory in which system-wide files to be loaded by Mathilda are
conventionally placed (configuration files, packages, kernel init files), as a
string. Mathilda creates it when it is permitted to (see
[below](#folders-and-initialization-files)); otherwise it need not exist.

| Platform | `$BaseDirectory` |
|----------|------------------|
| macOS | `/Library/Mathilda` |
| Linux / Unix | `/usr/share/Mathilda` |
| Windows | `%PROGRAMDATA%\Mathilda` (`C:\ProgramData\Mathilda` when unset) |

The `MATHILDA_BASE` environment variable, when set, replaces it (a trailing
separator is dropped). `Protected`.

## $UserBaseDirectory
The per-user counterpart of `$BaseDirectory`, as a string.

| Platform | `$UserBaseDirectory` |
|----------|----------------------|
| macOS | `~/Library/Mathilda` |
| Linux / Unix | `~/.Mathilda` |
| Windows | `%APPDATA%\Mathilda` (else `<home>\AppData\Roaming\Mathilda`) |

`~` is `$HomeDirectory`. The `MATHILDA_USERBASE` environment variable, when set,
replaces it. Left unset when there is no home directory. `Protected`.

```
{$BaseDirectory, $UserBaseDirectory}
(* {"/Library/Mathilda", "/Users/user/Library/Mathilda"} *)
```

### Folders and initialization files
`$BaseDirectory` and `$UserBaseDirectory` have the same contents:

| Entry | Use |
|---|---|
| `Applications/` | application packages; on `$Path`, so ``Needs["MyPkg`"]`` finds them |
| `Autoload/` | reserved for packages to load at startup; nothing reads it yet |
| `Kernel/init.m` | evaluated at every start |
| `Kernel/settings.m` | `$UserBaseDirectory` only: settings saved with `InitializationValue`; made by the first save |

- Every start of the `Mathilda` program (interactive, `-file` or pipe mode)
  creates whatever is missing. Existing files are never changed. So does `make`,
  through `Mathilda --create-directories`. Creating the system-wide tree needs
  administrator rights, and a failure is silent. `sudo make install` creates it
  (`Mathilda --create-base-directory`), except when staging with `DESTDIR`.
- A new `init.m` holds one comment and no code.
- `$BaseDirectory`'s `Kernel/init.m` is evaluated first, then the saved settings
  are applied, then `$UserBaseDirectory`'s `init.m` is evaluated. All run after the kernel's own bootstrap and before
  the interactive session's mods (`~/.mathilda/init.m`).
- An abort, an uncaught `Throw`, `Quit[]` or a syntax error stops that file only.
  It is reported on stderr and the session goes on.
- In pipe mode, text the files print goes to stderr, since stdout carries the
  protocol.
- A program that embeds the kernel (`mathilda_ffi.h`) neither creates the folders
  nor evaluates the files.

## InitializationValue
Saves the value that a setting has at the start of every later session.

- `InitializationValue[$name] = value` saves `value` and returns it.
- `InitializationValue[$name]` gives the saved value, or
  `Missing["Nonexistent", "$name"]`.
- `InitializationValue[$name] =.` removes the saved value.

`$name` can also be a string. `HoldFirst`, `Protected`.

| Setting | Values that can be saved |
|---|---|
| `$AllowInternet` | `True`, `False` |
| `$AutoArrayPacking` | `True`, `False` |
| `$AutoCompilation` | `True`, `False` |
| `$MaxExtraPrecision` | a non-negative integer, `Infinity` |
| `$RecursionLimit` | an integer that is at least 20 |

```mathematica
In[1]:= InitializationValue[$AllowInternet] = False
Out[1]= False

In[2]:= $AllowInternet
Out[2]= True
```

- The current session does not change, and an ordinary `$AllowInternet = False` is
  never saved.
- The values are kept in `Kernel/settings.m` of `$UserBaseDirectory`, one
  `$name = value;` per line. The user's `init.m` runs after it and can override it.
- `settings.m` is read, never evaluated. A line that is not a setting with a valid
  value is skipped with `InitializationValue::badfile`. While there is one, nothing
  can be saved, so that hand-written text is not lost.
- `MATHILDA_NO_PACK` and `MATHILDA_NO_AUTOCOMPILE` win over the saved
  `$AutoArrayPacking` and `$AutoCompilation`.
- Another variable is `InitializationValue::nosave`, another value `::badval`. A
  file that cannot be written is `::nowrite`.
- A program that embeds the kernel does not apply saved settings.

## $PreferencesDirectory
The directory in which user preferences are stored, as a string. As on the
reference system on every platform, it is the per-user base directory, so it
equals `$UserBaseDirectory` (`~/Library/Mathilda` on macOS, `~/.Mathilda` on
Unix, `%APPDATA%\Mathilda` on Windows) and follows `MATHILDA_USERBASE`.
`Protected`.

## $UserDocumentsDirectory
The user's default directory for documents, as a string:
- `XDG_DOCUMENTS_DIR`, when set (Linux / Unix only, the freedesktop user-dirs
  convention);
- else `~/Documents` (`<home>\Documents` on Windows), when that directory exists;
- else `$HomeDirectory`.

Left unset when there is no home directory. `Protected`.

```
{$PreferencesDirectory, $UserDocumentsDirectory}
(* {"/Users/user/Library/Mathilda", "/Users/user/Documents"} *)
```

## More directory variables
Added for issue #127, mapped to the Mathilda counterparts of the reference's
directories (`src/files.c`, `src/loadmodule.c`). All are `Protected` strings.
| Variable | Value |
|---|---|
| `$TopDirectory` | the same as `$InstallationDirectory` |
| `$LaunchDirectory` | the directory holding the running executable |
| `$InitialDirectory` | the working directory when Mathilda started |
| `$RootDirectory` | `"/"` (the system drive's root on Windows) |
| `$AddOnsDirectory` | `$BaseDirectory` |
| `$UserAddOnsDirectory` | `$UserBaseDirectory` |
| `$BasePacletsDirectory` | `FileNameJoin[{$BaseDirectory, "Paclets"}]` |
| `$UserBasePacletsDirectory` | `FileNameJoin[{$UserBaseDirectory, "Paclets"}]` |
| `$CacheBaseDirectory` | `~/Library/Caches/Mathilda` (macOS), `$XDG_CACHE_HOME/Mathilda` or `~/.cache/Mathilda` (Unix), `%LOCALAPPDATA%\Mathilda` (Windows); `MATHILDA_CACHE` overrides |

The reference's cloud and product-documents directories have no Mathilda
counterpart.

## $PathnameSeparator
The separator between directory names in a file name: `"/"`, or `"\\"` on
Windows. It is the default separator `FileNameJoin` uses. `Protected`.

## $InputFileName
The absolute path of the file currently being read, or `""` when none is.
- Set while a `-file` script runs, and while `Get` (or an internal module load)
  reads a file. It is restored afterwards, so a `Get` inside a script sees the
  inner file, and the script sees its own path again once the `Get` returns.
- The path is made absolute with `realpath` (`_fullpath` on Windows). If that
  fails, the path is used as given.
- No attributes, as in WL.
- ``System`Private`$InputFileName`` carries the same value and is swapped and
  restored with it (`Get`, `Needs`, `<<`, nested reads, a read stopped by a
  `Throw` or an abort). Packages locate their own folder through it: Rubi's
  `Rubi.m` reads ``DirectoryName[System`Private`$InputFileName]``. Its context
  is ``System`Private` `` and it prints in full, as in the reference.

## $Input
The name of the file currently being read by `Get` (or `Needs`, `<<`) as the
caller gave it — `Get["inner.m"]` reads with `$Input` = `"inner.m"` while
`$InputFileName` is the absolute path — or `""` when no file is being read
(including at the top level of a `-file` script). Restored after each read.

## FileNameJoin
Assembles a file name from a list of path components (or canonicalizes a lone name).
- `FileNameJoin[{"n1", "n2", ...}]` — join the components with the OS pathname separator.
- `FileNameJoin["name"]` — canonicalize a single name, normalizing separators to the OS form.
- `FileNameJoin[..., OperatingSystem->"os"]` — select the separator convention; `"os"` is `"Windows"`, `"MacOSX"`, or `"Unix"`.

**Features**:
- `Protected`.
- Pure string operation — does not touch the filesystem.
- Components may themselves contain separators; each is split into segments and rejoined, so duplicate and trailing separators collapse (`{"a//b", "c"}` → `"a/b/c"`).
- An empty (or separator-led) leading component yields an absolute path: `{"", "usr", "bin"}` → `"/usr/bin"`.
- `"Windows"` uses `\` and preserves a leading `\\server\share` UNC prefix as a single unit; `"MacOSX"`/`"Unix"` use `/`. The default is the host operating system's separator.
- `Options[FileNameJoin]` reports the `OperatingSystem` default.
- Given twice, the first `OperatingSystem` setting applies; options may also be given as a list of rules.
- `FileNameJoin[]` prints `FileNameJoin::argx` and stays unevaluated; a non-string/non-list argument, a list containing a non-string, or an unknown OS leaves the call unevaluated.

#### Basic Examples

```mathematica
In[1]:= FileNameJoin[{"usr", "local", "bin"}]
Out[1]= "usr/local/bin"

In[2]:= FileNameJoin[{"a/b", "c"}]  (* components may themselves contain separators *)
Out[2]= "a/b/c"

In[3]:= FileNameJoin[{"", "etc", "hosts"}]  (* an empty leading part gives an absolute path *)
Out[3]= "/etc/hosts"

In[4]:= FileNameJoin[{"dir1", "dir2"}, OperatingSystem -> "Windows"]  (* backslash separator *)
Out[4]= "dir1\dir2"
```

## FileNameSplit
Splits a file name into the `List` of its path components — the structural inverse of `FileNameJoin`.
- `FileNameSplit["name"]` — split using the OS pathname separator.
- `FileNameSplit[..., OperatingSystem->"os"]` — select the separator convention; `"os"` is `"Windows"`, `"MacOSX"`, or `"Unix"`.

**Features**:
- `Protected`.
- Pure string operation — does not touch the filesystem.
- A leading pathname separator marks an absolute path and yields a leading `""` part; trailing and duplicate separators are dropped (`"a//b/"` → `{"a", "b"}`).
- `"Windows"` treats a leading `\\server\share` UNC prefix as a single part and a drive like `C:` as an ordinary first part; `"MacOSX"`/`"Unix"` split on `/`. The default is the host operating system's separator.
- `Options[FileNameSplit]` reports the `OperatingSystem` default.
- Options may be given as a list of rules (`FileNameSplit["a/b", {OperatingSystem -> "Windows"}]`); the first setting applies.
- `FileNameJoin[FileNameSplit[name]]` reconstructs a canonicalized `name`.
- `FileNameSplit[]` prints `FileNameSplit::argx` and stays unevaluated; a non-string argument or an unknown OS leaves the call unevaluated.

#### Basic Examples

```mathematica
In[1]:= FileNameSplit["/home/user/data.csv"]  (* leading "" marks an absolute path *)
Out[1]= {"", "home", "user", "data.csv"}

In[2]:= FileNameSplit["a//b/c/"]  (* duplicate and trailing separators are dropped *)
Out[2]= {"a", "b", "c"}

In[3]:= FileNameJoin[FileNameSplit["/usr/local/bin"]]  (* Join inverts Split *)
Out[3]= "/usr/local/bin"

In[4]:= FileNameSplit["C:\\path\\file.txt", OperatingSystem -> "Windows"]  (* a drive is an ordinary first part *)
Out[4]= {"C:", "path", "file.txt"}
```

**Wave 4 G8.** The OperatingSystem default set by `SetOptions[FileNameSplit, ...]` (and `SetOptions[FileNameJoin, ...]`) is honoured; an explicit option still overrides it.

## FilePrint
Prints the raw textual contents of a file to standard output.
- `FilePrint["file"]` — print every line.
- `FilePrint["file", n]` (n > 0) — print the first `n` lines.
- `FilePrint["file", -n]` (n > 0) — print the last `n` lines.
- `FilePrint["file", m;;n]` — print lines `m` through `n` inclusive.
- `FilePrint["file", m;;n;;s]` — same, with step `s` (positive or negative).

**Features**:
- `Protected`.
- Bytes pass through verbatim via `fwrite`, including embedded NULs and non-UTF-8 sequences.
- Lines are 1-indexed; negative indices inside the `Span` count from the end (`-1` is the last line).
- `All` may appear in any `Span` slot (`All;;-1`, `1;;All;;2`, ...) and resolves to that slot's natural endpoint.
- A positive integer larger than the file's line count clamps to "print everything"; the same applies to `-n`.
- When the file's final line lacks a trailing `\n` and the selection actually emits it, `FilePrint` adds one so the next REPL prompt isn't appended to the file content.
- Bad selectors (zero step, wrong types, wrong arity) leave the call unevaluated rather than producing partial output.
- Returns `Null` on success and `$Failed` (with a `FilePrint::noopen` diagnostic, through the message funnel, so `Quiet` silences it and `Check` sees it) when the file cannot be opened.
- `File["file"]` (and a leading `~`) is accepted; a bignum count `n` prints every line.

**Example**:
```
FilePrint["/etc/hosts"]                  (* whole file *)
FilePrint["/etc/hosts", 3]               (* first 3 lines *)
FilePrint["/etc/hosts", -3]              (* last 3 lines  *)
FilePrint["/etc/hosts", 2;;5]            (* lines 2..5    *)
FilePrint["/etc/hosts", 5;;1;;-1]        (* lines 5..1 reversed *)
FilePrint["/etc/hosts", 1;;-1;;2]        (* every other line *)
```

## $Path
The list of directories, as strings, that `Get` (and so `Needs`) searches in
order for a relative file name or a package context. Implemented in
`src/readwrite.c` (`rw_search_path`).
- The default is the working directory `"."`, then `$UserBaseDirectory` and its
  `Applications` folder, then `$BaseDirectory` and its `Applications` folder.
- A relative file name that does not open as given is tried as `<dir>/<name>`
  for each entry. An absolute name never consults `$Path`.
- A context ``"A`B`"`` is looked for as `A/B.m`, `A/B.wl`, `A/B/init.m`,
  `A/B/init.wl`, `A/B/Kernel/init.m` and `A/B/Kernel/init.wl` under each entry.
- Empty strings and non-string entries are skipped. A `$Path` that is not a
  `List` searches only `"."`.
- An ordinary assignable variable with no attributes: extend it with
  `AppendTo[$Path, "dir"]`, or scope a change with `Block`.

```mathematica
In[1]:= $Path
Out[1]= {".", "/home/user/.Mathilda", "/home/user/.Mathilda/Applications",
         "/usr/share/Mathilda", "/usr/share/Mathilda/Applications"}

In[2]:= f = FileNameJoin[{$TemporaryDirectory, "mthdoc_spec_path.m"}]; WriteString[f, "Range[4]^2"]; Close[f];
        Block[{$Path = {$TemporaryDirectory}}, Get["mthdoc_spec_path.m"]]
Out[2]= {1, 4, 9, 16}

In[3]:= DeleteFile[f]; {First[$Path], FileExistsQ[f]}
Out[3]= {".", False}

In[4]:= Attributes[$Path]
Out[4]= {}
```

## Import: CSV, TSV and XLSX tables

| format | extensions | format name | library |
|---|---|---|---|
| comma-separated text | `.csv` | `"CSV"` | none (native C99) |
| tab-separated text | `.tsv` | `"TSV"` | none (native C99) |
| Office Open XML workbook | `.xlsx .xlsm` | `"XLSX"` | miniz, vendored (`src/external/miniz`) |

All three are in every build. `Export` writes CSV and TSV (see `Export`); XLSX is
read only. The code is `src/sciio/sciio_csv.c` and `src/sciio/sciio_xlsx.c`.

### CSV and TSV

`Import["f.csv"]` is a list of rows.

```mathematica
In[1]:= Export["/tmp/demo.csv", "city,visits,rate\nOslo,12,0.5\nRome,7,\n", "String"];
In[2]:= Import["/tmp/demo.csv"]
Out[2]= {{"city", "visits", "rate"}, {"Oslo", 12, 0.5}, {"Rome", 7, Missing["NotAvailable"]}}
In[3]:= Import["/tmp/demo.csv", {"Data", All, "visits"}]
Out[3]= {12, 7}
In[4]:= Import["/tmp/demo.csv", "ColumnTypes"]
Out[4]= <|"city" -> "String", "visits" -> "Integer64", "rate" -> "Real64"|>
```

| element | value |
|---|---|
| default, `"Data"` | the rows, under the header row when there is one |
| `{"Data", rows}`, `{"Data", rows, columns}` | a selection: each a `Part` spec; columns also by name. Positions count data rows. The header stays on top unless one row or one column is taken |
| `"RawData"` | the same with every cell the text in the file |
| `"ColumnLabels"` | the column names, or `None` without a header |
| `"ColumnTypes"` | `"Integer64"`, `"Real64"`, `"Boolean"`, `"Date"`, `"DateTime"`, `"Time"` or `"String"` for each column |
| `"RowCount"`, `"ColumnCount"`, `"Dimensions"` | sizes, the header not counted |

**A column has one type.** It is the narrowest that every cell of the column reads
as; integers and reals together are reals, dates and date-times are date-times,
and any other mixture is a column of strings (so `1` above `x` is `"1"`). Blanks
around a number are ignored, quoted or not.

- Integer: digits with an optional `-`, or `0x` hexadecimal. A `+` sign, a value
  past 64 bits, a decimal point or an `e` exponent makes a real.
- Boolean: `True`, `true`, `TRUE` and the same for false.
- Date: `YYYY-MM-DD` is `DateObject[{y, m, d}, "Day"]`; with a time after a blank or
  a `T`, `DateObject[{y, m, d, h, m, s}, "Second", "Gregorian", None]`. A zone
  (`Z`, `+02:00`) converts to UTC, with `0.` in the last place. `HH:MM` and
  `HH:MM:SS` are `TimeObject[{h, m, s}, "Second", None]`. Other date layouts stay
  strings, since `01/02/2024` does not say which number is the month.
- Missing: an empty cell, and the words `NA`, `N/A`, `NULL`, `NaN`, `inf`, `-`, `?`,
  `Missing` and their usual spellings, are `Missing["NotAvailable"]`; so is a real
  outside the double range.

**Header.** The first row is the header when some column is typed below it and has
text on top. Names are trimmed and made unique: a second `a` is `a-1`, an empty one
in column 2 is `Column2`. A first row of numbers is data; `"HeaderLines" -> 1` says
otherwise.

**Text rules.** RFC 4180: a quoted field may hold separators, line breaks and
doubled quotes. A quote inside a field that no separator or line end follows is a
character. Lines end in LF, CRLF or CR; blank lines are skipped. Rows may have
different lengths and none is dropped.

| option | default | effect |
|---|---|---|
| `"HeaderLines"` | `Automatic` | `0` no header; `1` the first row is the header; `n > 1` or `{rows, columns}` leaves that many off |
| `"SkipLines"` | `0` | lines to ignore at the start |
| `"FieldSeparators"` | `","` or a tab | a character, or a list of them |
| `"TextDelimiters"` | `"\""` | the quote character, or `None` |
| `"EmptyField"` | `Automatic` | what an empty cell becomes |
| `"MissingValues"` | `Automatic` | what every missing cell becomes; `None` keeps the text |
| `"FillRows"` | `False` | pad short rows with missing cells |
| `"Numeric"` | `True` | `False` leaves every cell a string |
| `CharacterEncoding` | `Automatic` | `"UTF8"`, `"ISO8859-1"`, `"WindowsANSI"`, `"UTF16"`, ... By default a byte-order mark decides, else UTF-8, else ISO 8859-1 |

A rectangular table of one numeric type with no header and nothing missing is a
packed array (`"ArrayType"` as for the array formats).

### XLSX

`Import["f.xlsx"]` is a list with one table per sheet. Each table runs from cell
A1 to the last row and column stored in the file.

| element | value |
|---|---|
| default, `"Data"` | every sheet's rows |
| `{"Data", sheet}`, `{"Data", sheet, rows, columns}` | one sheet, by name or position, and a part of it |
| `"Sheets"` | the sheet names; `{"Sheets", sheet, ...}` is `{"Data", sheet, ...}` |
| `"SheetCount"` | how many |
| `"Dimensions"` | `<|name -> {rows, columns}, ...|>` |
| `"Formulas"`, `{"Formulas", sheet, ...}` | the text of each cell's formula, `""` where there is none |

| cell | value |
|---|---|
| number | a `Real` (the format does not distinguish integers) |
| number formatted as a date or time | `DateObject[{y, m, d, h, m, s}, "Instant", "Gregorian", None]`; below one day, `TimeObject[{h, m, s}, "Instant", None]` |
| text | a `String`, without its formatting |
| `TRUE`, `FALSE` | `True`, `False` |
| an error such as `#DIV/0!` | `Missing["NotAvailable"]` |
| empty | `""`, or the value of `"EmptyField"` |
| formula | the result the spreadsheet last saved |

`"HeaderLines" -> n` or `{rows, columns}` leaves off heading rows and columns. Both
the 1900 and the 1904 date systems are read. A sheet that is all numbers is packed.

A file that is not a workbook, or a damaged one, is `Import::fmterr`; one that is
password-protected or in the older binary `.xls` format is `Import::xlsxenc`. Cell
styles, images, charts and named ranges are not imported.
