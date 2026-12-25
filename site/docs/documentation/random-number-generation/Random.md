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

## Examples (2)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= SeedRandom[1]; Head /@ {Random[], Random[Real, {-1, 1}], Random[Integer, {1, 6}], Random[Complex]}
Out[1]= {Real, Real, Integer, Complex}

In[2]:= Precision[Random[Real, {0, 1}, 30]]
Out[2]= 30.0
```

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [SeedRandom](../../random-number-generation/SeedRandom/), [RandomReal](../../random-number-generation/RandomReal/), [RandomInteger](../../random-number-generation/RandomInteger/), [RandomComplex](../../random-number-generation/RandomComplex/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/random-number-generation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/random-number-generation.md)
- Tests: [`tests/test_random.c`](https://github.com/stblake/mathilda/blob/main/tests/test_random.c)
