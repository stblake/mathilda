# Declaring notation

Evaluate a declaration before entering the expression that uses it.
For example, enter the following two lines separately.

```
Notation[RowBox[{"<", a__, ">"}] ⟺ v[a__]]
3<1,2>
```

The second line reads as `3*v[1,2]`. The declaration gives `v` a spelling.
Arithmetic on `v` is up to its definitions. Use `InputForm` or `FullForm`
to inspect the underlying expression. Its meaning survives a change of
notation.

## Supported patterns

| Declaration | Meaning |
|---|---|
| `Notation[RowBox[{"<", a__, ">"}] ⟺ v[a__]]` | One or more components |
| `Notation[RowBox[{"(", a__, ")"}] ⟺ p[a__]]` | Two or more components. `(x)` still groups x |
| `Notation[RowBox[{"∇", f_}] ⟺ Grad[f_, {x,y}]]` | Gradient with a fixed variable list |
| `Notation[RowBox[{"∇·", f_}] ⟺ Div[f_, {x,y}]]` | Divergence |
| `Notation[RowBox[{"∇×", f_}] ⟺ Curl[f_, {x,y}]]` | Curl |
| `Notation[RowBox[{"∇²", f_}] ⟺ Laplacian[f_, {x,y}]]` | Laplacian |
| `InfixNotation["⊙", pair]` | `a⊙b` reads as `pair[a,b]`, at the glyph's existing precedence |

These declarations cover literal `RowBox` templates, a matching named slot,
and a symbolic head. A prefix can also map to a one-argument head. The
optional second argument is a nonempty, literal list of symbols. Its order
matters. With `{x,y}` declared, `MakeBoxes[Grad[f,{x,y,z}]]` retains the
variable subscript. Both `StandardForm` and `TraditionalForm` boxes can be
read back with `MakeExpression`. The expression held by `MakeBoxes` is
available even when evaluation of that expression would produce a number.

Use `⟹` for reading only and `⟸` for writing only. `RemoveNotation` takes
the same argument as `Notation`. `RemoveInfixNotation["⊙", pair]` restores
the original operator. Conflicting declarations issue a message and leave
the previous definition in force. Named infix characters with a built-in
ASCII operator spelling, such as `×`, retain that meaning. Arbitrary box
patterns, evaluation callbacks and `Symbolize` are outside this subset.

Declarations take effect on evaluation. Reading or holding them leaves the
session unchanged. A `Block` restores the incoming declarations on exit.
The body has already been parsed when evaluation starts. Use a new input
string to read locally declared syntax inside that body.

```
Block[{}, Notation[RowBox[{"<", a__, ">"}] ⟺ v[a__]];
  ToExpression["3<1,2>", InputForm, HoldComplete]]
```

## Where declarations apply

Notation is a property of typed input, not of the parser. A declaration is
honoured only by the user-facing readers: the interactive REPL and `Dialog`
line readers, `-file` scripts, the NDJSON pipe (and so the notebook front
end), `ToExpression`, `SyntaxQ` and `MakeExpression`. Everything else reads
plain syntax: system and library `.m` files loaded lazily or by `Needs`,
definitions the kernel builds internally, and a user's own `Get["file.m"]`
or `<<file`. A file is a program, written to be read the same way in every
session, so it keeps one meaning whatever notation happens to be declared.
To read a file with the session's notation, read it as a string:
`ToExpression[ReadString["file.m"]]`.

A reader switches notation on only while it reads; what it read is evaluated
with notation off. So `ToExpression` evaluating a statement that calls `Get`
reads the file plainly, and a `ToExpression` inside a file loaded by `Get`
honours notation for its own string. A declaration such as
`Notation[RowBox[{a_, " ", b_}] ⟺ beside[a_, b_]]` therefore changes nothing
about how `RSolve` or `FourierTransform` load their rules.

`RemoveNotation` of a declaration that is not in effect issues
`RemoveNotation::notdef` and returns `$Failed`.

## Typed input

Mathilda also uses these declarations for plain text. In operand position,
`<a>` is a one-component vector and `<a,b>` has two components. Empty
components are errors. Write `<(x>y),z>` for a comparison inside a vector.
Unambiguous nested pairs such as `<<1,2>,<3,4>>` work. Spaces as in
`< <1,2>, <3,4> >` make the nesting clear. `<<file` and `<<123` are file
reads. Write `(3*<a,b>) >> file` if a file write is intended. Leave a space
between a vector delimiter and a comparison, as in `<x,y> > a`. After a
statement separator the reader expects an operand, so `a=1; <x,y>`
returns the vector.

After an operand, the reader checks for a comma and a matching closer
at the same depth. It decides locally, without retrying the statement.

| Input | Reading |
|---|---|
| `3<a,b>+c` at the top level | `3*v[a,b]+c` |
| `f[3<a,b>]` | `f[3*v[a,b]]` |
| `{3<a,b>.<c,d>}` | A list containing one dot product |
| `{3<a,b>c, <1,2>}` | `{3<a, b>c, v[1,2]}` |
| `f[3<a,b>-c]` | `f[3<a, b > -c]` |
| `(3<a,b>c,d)` with points enabled | `p[3<a, b>c, d]` |

Inside a list or argument sequence a following operand or unary sign can
complete two comparisons. Use `3*<a,b>` to request multiplication explicitly
there. Braces continue to denote lists, including ranges and option lists.

`\[Del]` spells `∇`. Mathilda also accepts `\[Nabla]` as an input alias.
Both escapes give the same character in typed expressions and strings,
including strings in `RowBox`. For example,
`ToCharacterCode["\[Nabla]\[Del]\[CapitalDelta]"]` gives
`{8711, 8711, 916}`. The last character is `Δ`. Output still uses `∇`
or the head `Del`. The ordinary symbol `Nabla` keeps its meaning.

A declared `∇·` also accepts the ordinary period in `∇.F`, `∇.∇f` and
`∇.(f F)`. The period in `∇f.g` still takes a dot product, and `∇.5`
takes the gradient of a decimal number. A declared `∇×` accepts both `∇\[Times]` and
`∇\[Cross]`, and a declared `∇²` accepts `∇^2`.
Calls and powers bind inside the prefix, while
products, dot products and sums bind outside. Thus `∇f[x,y]+g` adds g to
the gradient and `∇(f g)` differentiates a product.

## Ordered products and bracketed grids

These declarations are independent and inactive by default. The names on
the right are ordinary heads supplied by the author.

```wl
Notation[RowBox[{"[", GridBox[g_], "]"}] ⟺ g_]
Notation[SuperscriptBox[a_, "T"] ⟺ raised[a_]]
Notation[RowBox[{a_, " ", b_}] ⟺ beside[a_, b_]]
Notation[RowBox[{a_, ".", b_}] ⟺ contract[a_, b_]]
```

With these rules, `HoldComplete[u^T v]` contains `beside[raised[u], v]`
and `HoldComplete[v u^T]` contains `beside[v, raised[u]]`. A longer chain
groups from the left. Parentheses can change this grouping. The reader
constructs the calls before evaluation, so names can remain unresolved
until the corresponding values or definitions are available. The author
decides which shapes transpose, contract or scale.

A script rule accepts one literal ASCII letter. `u^(T)` and `Power[u,T]`
remain powers. Juxtaposition covers both a space and adjacent operands.
An explicit `*`, `Times` or `Dot` retains its ordinary meaning. Use
`⟹` for input alone or `⟸` for output alone. With both directions
enabled, unresolved expressions print in the same order in text and
boxes. Use `RemoveNotation` with the original rule to restore the
previous spelling.

A square-bracketed GridBox reads as a nonempty rectangle of lists. A
column has one cell per row. A single cell gives a 1 by 1 matrix. The
output direction displays rectangular two-dimensional lists in brackets,
including lists of records with that shape. Text calls such as `f[x]`
and part extraction such as `a[[1]]` are unaffected.

In a flat row with this grid declaration, let `[A]` stand for the three
boxes `"["`, a `GridBox` and `"]"`. A name directly followed by those boxes
is a call. A space before the opening bracket makes the grid a factor.
Thus `u[A]` calls `u`, while `u [A]` multiplies. The same distinction
applies to `f[A][B]` and `f[A] [B]`. A derivative or a part can also
serve as a head, so `f'[A]` and `f[[1]][A]` are calls.

After a number, a parenthesized expression, a grid or a transpose
script, the grid is a factor even without a space. For example,
`2[A]`, `(a+b)[A]` and `[A]^T [B]` use the declared juxtaposition rule
or ordinary `Times` if that rule is absent. A leading minus in `-[A]`
negates the grid. These conventions apply only to bracketed grid boxes.

When each bracket is a separate token, the inner brackets of `Det[[A]]`
enclose a declared grid. The same rule gives `Dot[[A], [B]]` two matrix
arguments. Ordinary indices such as `a[[1, 2]]` still select parts.
The single token `[[` always starts part extraction, even before a grid.

## Literal coordinate templates

A second string argument to `Notation` specifies a complete fused token.
For example, enter these declarations in a separate, fresh session.

```
Notation[FractionBox["∂",RowBox[{"∂","x"}]] ⟺ basis[x],"∂/∂x"]
Notation[RowBox[{"∂","x"}] ⟹ basis[x],"∂x"]
Notation[RowBox[{"d","x"}] ⟺ dual[x],"dx"]
```

The marker is one ASCII letter or ∂. The coordinate is a literal
symbol of 1 to 48 ASCII letters. Its spelling must match the box,
the fused token and the argument of the unary head. The fraction
requires the same marker on both levels. Use `RemoveNotation` with
the same arguments to remove a rule. These declarations provide input
and output only.

## Opt-in attributes

Use `SetAttributes` and `ClearAttributes` on an expression head to
enable and disable these independent behaviours.

* `UpValuesBeforeThreading` lets an upvalue match an entire list before
  a `Listable` function threads. Ordinary threading follows if no rule applies.
* `UpValuesForDerivative` lets `Derivative` use a marked head's `D` rule at
  each step. Without the attribute the rule applies to direct calls of `D`.

## Iterator ranges

Enable `BookRanges` on the desired iterator heads.
The attribute is off by default. In an iterator position
`a <= t <= b` and `b >= t >= a` stand for `{t,a,b}`. Mix forms freely,
including a stepped iterator such as `Table[t+u,0<=t<=2,{u,t,4,2}]`.
In `Integrate[f,0<=x<=1,0<=y<=x]`, as with braces, the first range is
outermost and the second supplies the inner limits. Integral boxes show
the usual limits and retain the original comparison for input.

The notation works in `Plot`, `Plot3D`, `PolarPlot`, `ParametricPlot`,
`ParametricPlot3D`, `ContourPlot`, `DensityPlot`, `RegionPlot`, `VectorPlot`,
`StreamPlot`, `Integrate`, `NIntegrate`, `Table`, `Do`, `Sum`, `Product`,
`Animate`, `Manipulate` and the independent variable slot of `DSolve`
and `NDSolve`. Conditions in bodies, assumptions and options keep their
ordinary meaning. In particular, `Select[Range[5],1<=#<=3&]` filters a list.

Use a variable between two bounds. Constants, one-sided conditions and
conjunctions give a `range` message. Use braces for steps or descending
numeric limits. Literal numbers are compared before evaluation. Symbolic
limits pass through as written. Strict signs work for continuous ranges.
For discrete iterators use closed bounds, except that a strict sign at
infinity is allowed in sums and products, as in `Sum[1/k^2,1<=k<Infinity]`.

The underlying function still determines variable scope. With `t=5`,
`Table[t,0<=t<=2]` localizes `t`, whereas `Integrate[t,0<=t<=1]` can
remain `Integrate[5,{5,0,1}]`, exactly like the brace form. Clear assigned
integration and differential equation variables before use.
