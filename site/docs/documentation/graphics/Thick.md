# Thick

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Thick`**

A graphics directive for thick lines: Thickness\[Large\].

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Thick
Out[1]= Thickness[Large]

In[2]:= Thin
Out[2]= Thickness[Tiny]
```

### Applications (4)

A name for a Thickness value

```mathematica
In[3]:= Thick
Out[3]= Thickness[Large]
```

A default line below a thick one

```mathematica
In[4]:= Graphics[{Line[{{0, 0}, {2, 0}}], Thick, Line[{{0, 1}, {2, 1}}]}]
Out[4]= -Graphics-
```

Emphasis on the first curve

```mathematica
In[5]:= Plot[{Sin[x], Sin[x - 1]}, {x, 0, 2 Pi}, PlotStyle -> {Thick, Thin}]
Out[5]= -Graphics-
```

Combined with a colour

```mathematica
In[6]:= Plot[Exp[-x] Cos[5 x], {x, 0, 3}, PlotStyle -> Directive[Thick, Darker[Red]]]
Out[6]= -Graphics-
```

## Implementation notes

**What it is.** `Thick` is a protected symbol with an own-value, set by `register_directive` in
`src/graphics/graphics_init.c`. It evaluates to `Thickness[Large]`, so no renderer ever sees the
symbol itself once the graphic has been evaluated.

**Effect.** `gfx_thickness_pts` in `src/graphics/plot_common.c` asks `gfx_named_size` for the width of
`Large`, which is 3 points. The result does not depend on the plot size. The window, PDF and notebook
renderers use the same function. Because the symbol is protected, an assignment such as `Thick = 5` is
refused.

- Inert, `Protected` heads; `Thick`/`Thin` are `Protected` OwnValues.

**Attributes:** `Protected`.

## References

**See also:** [AbsoluteThickness](../../graphics/AbsoluteThickness/), [AbsolutePointSize](../../graphics/AbsolutePointSize/), [Thin](../../graphics/Thin/), [Protected](../../expression-information/Protected/)

- Source: [`src/graphics/graphics_init.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_init.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)

## Notes & additional examples

### Notes

`Thick` evaluates to `Thickness[Large]`, a line 3 points wide. `Thin` is the opposite. For another width
use `Thickness[r]` or `AbsoluteThickness[d]`.
