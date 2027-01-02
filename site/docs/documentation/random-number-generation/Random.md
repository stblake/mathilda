# Random

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Random[]`**

gives a uniformly distributed pseudorandom Real in the range 0 to 1.

**`Random[type]`**

gives a pseudorandom number of the given type: Real (0 to 1), Integer (0 or 1, each with probability 1/2) or Complex (in the unit square, real and imaginary parts 0 to 1).

**`Random[type, {min, max}]`**

gives a pseudorandom number of the given type in the range min to max: for Integer, an integer from min to max inclusive; for Complex, a number in the rectangle with corners min and max.

**`Random[type, max]`**

gives a pseudorandom number in the range 0 to max (for Complex, the rectangle with corners 0 and max).

**`Random[type, range, n]`**

gives a Real or Complex number with n digits of precision. Random is a superseded form, kept so that older programs run. Random\[\] and Random\[Real, ...\] are RandomReal\[...\], Random\[Integer, ...\] is RandomInteger\[...\] and Random\[Complex, ...\] is RandomComplex\[...\]; precision n becomes WorkingPrecision -\> n. Random draws from the same generator as RandomReal, RandomInteger and RandomComplex, so SeedRandom\[s\] makes its results repeatable, and a seeded Random\[Real, range\] gives the same number as RandomReal\[range\]. Any other argument list is returned unevaluated. New code should use RandomReal, RandomInteger, RandomComplex, RandomChoice or RandomVariate.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= SeedRandom[1]; Head /@ {Random[], Random[Real, {-1, 1}], Random[Integer, {1, 6}], Random[Complex]}
Out[1]= {Real, Real, Integer, Complex}

In[2]:= Precision[Random[Real, {0, 1}, 30]]
Out[2]= 30.0
```

### Applications (10)

A real number between 0 and 1

```mathematica
In[3]:= SeedRandom[1]; Random[]
Out[3]= 0.811612
```

The same draw with the newer name

```mathematica
In[4]:= SeedRandom[1]; RandomReal[]
Out[4]= 0.811612
```

Ten throws of a die

```mathematica
In[5]:= SeedRandom[2]; Table[Random[Integer, {1, 6}], {10}]
Out[5]= {5, 4, 4, 2, 3, 5, 3, 5, 3, 6}
```

Without a range: 0 or 1

```mathematica
In[6]:= SeedRandom[2]; Table[Random[Integer], {10}]
Out[6]= {0, 0, 1, 0, 1, 0, 0, 1, 1, 0}
```

```mathematica
In[7]:= SeedRandom[3]; Random[Real, {-1, 1}]
Out[7]= -0.897097
```

With 30 digits

```mathematica
In[8]:= SeedRandom[3]; Random[Real, {0, 1}, 30]
Out[8]= 0.0557856841450122177306298418047
```

In the unit square

```mathematica
In[9]:= SeedRandom[4]; Random[Complex]
Out[9]= 0.679573 + 0.606175*I
```

In the rectangle with these corners

```mathematica
In[10]:= SeedRandom[4]; Random[Complex, {-1 - I, 1 + I}]
Out[10]= 0.359145 + 0.212351*I
```

Integers inside a range with non-integer ends

```mathematica
In[11]:= SeedRandom[5]; Union[Table[Random[Integer, {3/2, 9/2}], {50}]]
Out[11]= {2, 3, 4}
```

A rough estimate of Pi

```mathematica
In[12]:= SeedRandom[6]; 4. Count[Table[Random[]^2 + Random[]^2 < 1, {2000}], True]/2000
Out[12]= 3.172
```

## Implementation notes

**Algorithm.** `builtin_random` translates the old calling forms. No arguments, or the type `Real`, becomes `RandomReal`; `Integer` becomes `RandomInteger`; `Complex` becomes `RandomComplex`. A range is passed on unchanged, and a third argument becomes the option `WorkingPrecision`. The distribution, the generator and the meaning of the range are those of the function called.

`Random[Integer, range]` is the exception. `RandomInteger` needs integer bounds, while the old form accepts any numeric ones and in either order. `legacy_integer_draw` rounds the lower end up and the upper end down with `Ceiling` and `Floor`, swaps the ends if necessary, and draws with `random_integer_range`. If no integer lies in the range it gives the message `Random::randn`.

**Data structures.** The shared generator state: `xoshiro256++` for machine-size draws and a GMP generator for larger ones. `SeedRandom` sets both.

**Complexity / limits.** One number per call. Filling an array with `Table` and `Random` is much slower than one call of `RandomReal[range, n]`. An unknown type, more than three arguments, or a precision together with `Integer` leaves the call unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [SeedRandom](../../random-number-generation/SeedRandom/), [RandomReal](../../random-number-generation/RandomReal/), [RandomInteger](../../random-number-generation/RandomInteger/), [RandomComplex](../../random-number-generation/RandomComplex/)

- Source: [`src/random.c`](https://github.com/stblake/mathilda/blob/main/src/random.c)
- Specification: [`docs/spec/builtins/random-number-generation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/random-number-generation.md)
- Tests: [`tests/test_random.c`](https://github.com/stblake/mathilda/blob/main/tests/test_random.c)

## Notes & additional examples

### Notes

- `Random` is kept for older programs. New code should use `RandomReal`, `RandomInteger` and `RandomComplex`, which can also produce a whole array in one call.
- `Random[type, range]` takes `Real`, `Integer` or `Complex`. A single number `max` as range means `{0, max}`. Both ends of an integer range are included.
- `Random[Real, range, n]` and `Random[Complex, range, n]` give numbers of precision `n`.
- The results depend on the state of the generator. Use `SeedRandom` to get the same numbers again.
- See also `RandomReal`, `RandomInteger`, `RandomComplex`, `SeedRandom`.
