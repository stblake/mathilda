# RevolutionPlot3D

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RevolutionPlot3D[f, {t, tmin, tmax}]`**

Revolve {t, 0, f} about the z axis through a full turn. A pair gives {x, z}, a triple gives {x, y, z}. A list of profiles draws several surfaces.

**`RevolutionPlot3D[f, {t, tmin, tmax}, {p, pmin, pmax}]`**

Use the given angle range in radians. RevolutionAxis accepts "X", "Y", "Z" or a nonzero direction vector. Other options as for ParametricPlot3D.

## Examples

_No verified examples yet for this function._

## Algorithm

parametricplot3d.c — ParametricPlot3D[body, {t, tmin, tmax}, opts...]

```text
                    — ParametricPlot3D[body, {t, tmin, tmax}, {u, umin, umax}, opts...]
```

HoldAll: the body and all iterator specs are unevaluated when received.

One-iterator form:

```text
  body must evaluate to {x, y, z} for each t. Single body or
  {body1, body2,...} (list of bodies) for multi-curve.
  Adaptive 3D sampling with a Euclidean chord-deviation test in (x,y,z) space.
  Three interior probes per interval prevent aliasing against periodic curves.
  Output: Graphics3D[{Line[...], ...}, opts].
```

Two-iterator form:

```text
  body evaluates to {x, y, z} for each (t, u) pair.
  Samples a PlotPoints x PlotPoints grid and builds Polygon[] quads,
  like Plot3D but driven by a parametric mapping instead of f(x,y).
  Output: Graphics3D[{Polygon[...], ...}, opts].
```

In both forms the body can be any expression that evaluates to a 3-element numeric list: a literal {fx, fy, fz}, or a computed form, as long as the result has head List and exactly three finite-real elements. ColorFunction receives scaled (x,y,z) coordinates (spatial, not parameter), identical to Plot3D's convention. "Rainbow" sweeps hue over the z-extent.

## Implementation notes

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [RevolutionAxis](../../other-advanced/RevolutionAxis/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_plot3d_styles.c`](https://github.com/stblake/mathilda/blob/main/tests/test_plot3d_styles.c)
