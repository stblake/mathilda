---
source: src/graphics/graphics_init.c
---
**Algorithm.** `builtin_rgbcolor` only normalises its input. A single list argument of three or four
elements becomes the flat form. A single string starting with `#` is read by `rgbcolor_from_hex`,
which accepts 3, 4, 6 or 8 hex digits, doubles the digits of the short forms and divides each byte by
255. Every other call returns `NULL`, so `RGBColor[r, g, b]` stays as an inert expression. The named
colours (`Red`, `Orange`, ...) are protected own-values registered by `register_color`.

**Data structures.** A colour is an ordinary function node with three or four numeric arguments. The
renderers turn it into a pixel colour: `resolve_color` in `src/graphics/render.c` for the window, and
matching readers in `graphics_export.c` (PDF) and `graphics_json.c` (notebook and web figures).

**Complexity / limits.** The work is constant. The channels are not range checked: a value outside 0
to 1 is stored as given, and the window renderer multiplies it by 255 without clamping.
