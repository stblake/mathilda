---
source: src/imageio.c
---
**Algorithm.** `builtin_importstring` writes the data to a temporary file and imports that file, so
every format of `Import` works without a second reader. `string_bytes` turns the string into
bytes: its UTF-8 text, or, when all characters are below 256 and the bytes begin like a known
binary format, those bytes themselves, so that the characters of an image file can be
given as a string. `import_temp` then calls the same `import_file` as `Import`, with the
remaining arguments passed on, and removes the file.

With no format given and a file name that says nothing, `sniff_format` chooses from the
contents: signatures of images and scientific formats first, then `"Table"` for at least two
lines with the same number of fields, then `"Text"`.

**Data structures.** A byte buffer and the temporary file.

**Complexity / limits.** Two passes over the data plus the import itself. A first argument that is
not a string gives `ImportString::string` and the call stays unevaluated. An unknown format
gives `Import::fmtnosup` and `$Failed`; an option the format does not take gives
`Import::optx`. If the temporary file cannot be written the result is `$Failed` with
`ImportString::tmpfile`. `Protected`.
