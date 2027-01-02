# RandomChoice

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RandomChoice[{e1, e2, ...}]`**

gives a pseudorandom choice of one of the ei.

**`RandomChoice[list, n]`**

gives a list of n pseudorandom choices.

**`RandomChoice[list, {n1, n2, ...}]`**

gives an n1 x n2 x ... array of pseudorandom choices.

**`RandomChoice[{w1, w2, ...} -> {e1, e2, ...}]`**

gives a pseudorandom choice weighted by the wi.

**`RandomChoice[wlist -> elist, n]`**

gives a list of n weighted choices.

**`RandomChoice[wlist -> elist, {n1, n2, ...}]`**

gives an n1 x n2 x ... array of weighted choices.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= SeedRandom[42]; RandomChoice[{a, b, c, d, e}]
Out[1]= e

In[2]:= SeedRandom[42]; RandomChoice[{a, b, c}, 5]
Out[2]= {c, a, c, c, c}

In[3]:= SeedRandom[42]; Dimensions[RandomChoice[{1, 2, 3}, {3, 4}]]
Out[3]= {3, 4}

In[4]:= RandomChoice[{1, 0, 0} -> {a, b, c}]
Out[4]= a

In[5]:= RandomChoice[{1, 0} -> {x, y}, 5]
Out[5]= {x, x, x, x, x}

In[6]:= RandomChoice[x]
Out[6]= RandomChoice[x]
```

### Applications (4)

One element, chosen uniformly

```mathematica
In[7]:= SeedRandom[1]; RandomChoice[{a, b, c, d}]
Out[7]= d
```

Ten draws, with replacement

```mathematica
In[8]:= SeedRandom[1]; RandomChoice[{1, 2, 3, 4, 5, 6}, 10]
Out[8]= {5, 5, 1, 5, 2, 4, 6, 4, 1, 1}
```

A 3x3 array of draws

```mathematica
In[9]:= SeedRandom[1]; RandomChoice[{0, 1}, {3, 3}]
Out[9]= {{1, 1, 0}, {0, 0, 1}, {1, 1, 0}}
```

Weighted: c dominates

```mathematica
In[10]:= SeedRandom[1]; RandomChoice[{0.1, 0.1, 0.8} -> {a, b, c}, 12]
Out[10]= {c, c, b, c, b, c, c, c, a, b, c, c}
```

## Options & behaviour

- **Array-valued choices pack too** (v0.6465). Choices that are all rectangular
  arrays of one machine head and one shape give a packed array of shape
  `dims ++ cellShape`. So `RandomChoice[w -> {{3, 1}, {3, -1}}, 10^6]` is a packed
  `10^6 × 2` integer array (20 ms, was 35 ms boxed), which a following
  `FoldList[#2[[1]] + #2[[2]]/#1 &, ...]` reads directly. It is one draw per cell,
  in the same order as the boxed path. Ragged or mixed choices keep the boxed
  path.

Weights that overflow a double (an exact `10^400`) or whose sum does are rescaled by
the largest (read through log2), so only their ratios matter. RandomSample's weights alike.

## Implementation notes

**Algorithm.** `builtin_randomchoice` (in `src/random.c`) selects elements *with replacement*. For the uniform form `RandomChoice[{e1,...,ek}]`, `random_index(k)` draws an index with `mpz_urandomm` over the shared Mersenne Twister state and the chosen element is deep-copied. For the weighted form `RandomChoice[{w1,...}->{e1,...}]`, the handler builds a cumulative-weight array and `weighted_random_index` performs inverse-CDF sampling: it draws `u = U(0,1) * total` and **binary-searches** for the first index whose cumulative weight exceeds `u` (O(log k) per draw). The `RandomChoice[spec, n]` and `RandomChoice[spec, {n1,...}]` forms recurse over the dimension spec via `random_choice_array` / `weighted_choice_array`, drawing one element per leaf. Selection is always with replacement; for sampling without replacement see `RandomSample`.

- `Protected`.
- `RandomChoice[{e1, e2, ...}]` chooses with equal probability between all of the ei.
- RandomChoice gives a different sequence of pseudorandom choices whenever you run Mathilda. You can start with a particular seed using SeedRandom.
- Weighted selection uses cumulative weight binary search for efficient O(log n) per choice.
- Weights must be non-negative real numbers with a positive total.
- **Packed result.** When every choice is a machine `Real` (or every one a machine
  `Integer`), `RandomChoice[list, n]` and `RandomChoice[list, {n1, ...}]` (uniform or
  weighted) write their answer straight into a packed array, so a pipeline such as
  `Exp[Mean[Log[RandomChoice[{1., 2.}, 10^6]]]]` stays on the buffer path end to end
  (17 ms, from 330 ms when the result was 10^6 boxed copies). The draws are the same
  sequence, in row-major order, as the boxed path, so a seeded call gives identical
  values either way.
- **Batched draws.** The indices are drawn a block of 1024 at a time with the
  generator state held in registers, then gathered into the buffer:
  `RandomChoice[{1., 2.}, 10^6]` takes ~1.6-2.5 ms (from ~6 ms; numpy's
  `default_rng(1).choice([1.0, 2.0], 10**6)` takes ~18 ms on the same machine).
  The stream is unchanged: n batched draws are exactly n single `RandomChoice`
  calls, and leave the generator in the same state. Mixed or symbolic choices (`{1, 2.}`, `{a, b}`) build an
  ordinary List.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Real](../../expression-information/Real/), [Integer](../../expression-information/Integer/)

- Source: [`src/random.c`](https://github.com/stblake/mathilda/blob/main/src/random.c)
- Specification: [`docs/spec/builtins/random-number-generation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/random-number-generation.md)
- Tests: [`tests/test_audit_graphs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphs.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_audit_random_number_generation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_random_number_generation.c)

## Notes & additional examples

### Notes

`RandomChoice` selects **with replacement**, so the same element can appear more
than once and a count larger than the list is fine. For selection *without*
replacement, see `RandomSample`.

The weighted form `RandomChoice[{w1, ...} -> {e1, ...}]` draws each element with
probability proportional to its weight; weights need not sum to `1` and are found
by inverse-CDF with a binary search. A count `n` returns a flat list and `{n1, ...}`
a nested array, each leaf an independent draw.

Every example is seeded with `SeedRandom`, so the choices shown reproduce exactly.
The bare `RandomChoice[list]` returns a single element (a scalar); the `n`-forms
return lists.
