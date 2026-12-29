# miniz (vendored, unmodified)

`miniz.c` / `miniz.h` 3.1.2 by Rich Geldreich, RAD Game Tools and Valve
Software: MIT license (see `LICENSE`), <https://github.com/richgel999/miniz>.

An `.xlsx` workbook is a ZIP archive of XML parts, and this is what opens the
archive. It is vendored rather than taken as a system dependency so that
`Import["book.xlsx"]` works in every build on every platform: one C file with
no dependency beyond libc.

**Do not edit these files.** The features used are selected, and warnings
suppressed, at the single point of inclusion (`src/sciio/sciio_zip.c`), so the
upstream text stays byte-identical to the release archive:

    https://github.com/richgel999/miniz/releases/download/3.1.2/miniz-3.1.2.zip
    sha256 f0446d863f9c19926ad9483c523fdc42e42b8d4a6a431d27e09d49c79a140d9a
