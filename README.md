# octonion

Octonion-style objects in pure Rust.

## What an octonion is

An octonion is 8 scalars:

```text
[ r, i1, i2, i3, i4, i5, i6, i7 ]
```

`r` is the real part. `i1..i7` are seven imaginary parts, each attached to its own basis unit `e1..e7`. In memory it is just `[T; 8]`. Everything interesting is in how two of them multiply.

It is the next step in a fixed chain of types, each made by pairing two of the previous one:

| Type | Scalars | Built from |
|---|---|---|
| real | 1 | - |
| complex | 2 | 2 reals |
| quaternion | 4 | 2 complex |
| octonion | 8 | 2 quaternions |

Each step up gains room and loses a guarantee. The octonion is the last step that still has a working division.

## What it does like a vector

Addition, subtraction, negation and scaling by a scalar are component-wise. Nothing surprising. If you only ever add octonions, you have an 8-wide vector.

## Multiplication

Multiplying two octonions is bilinear: every component of the left side multiplies every component of the right side, and a fixed 8x8 table says where each product lands and with what sign. The table follows three rules:

- `1` is the identity.
- Every imaginary unit squares to `-1`: `e_n * e_n = -1`.
- Two different imaginary units multiply to a third one, signed: `e_a * e_b = ±e_c`, and swapping them flips the sign: `e_b * e_a = -(e_a * e_b)`.

The seven units sort into seven triples where each pair produces the third. Which triples, and which direction is positive, is a convention. This crate picks one and documents it, and the results are only comparable between code using the same convention.

## What you keep

- **Conjugate**: negate the seven imaginary parts.
- **Norm**: square root of the sum of squares of all 8 parts, the same as an 8D vector length.
- **Norm is multiplicative**: `|a * b| == |a| * |b|`. Multiplying unit octonions always gives a unit octonion.
- **Inverse**: every non-zero octonion has one, `a⁻¹ = conj(a) / |a|²`, and it cancels from either side: `a⁻¹ * (a * b) == b` and `(b * a) * a⁻¹ == b`.
- **Powers are well defined**: `a * a * a` gives the same result however you group it, so `pow(n)` means one thing.
- **Two values always associate**: any expression built from only two distinct octonions (and their conjugates and inverses) gives the same result regardless of parentheses.

## What you lose

- **Order matters**: `a * b != b * a` in general. Quaternions already have this.
- **Grouping matters**: `(a * b) * c != a * (b * c)` in general, once three distinct values are involved. This is new at the octonion level and is the main thing to design around.

The grouping difference is not rounding error. It holds with exact integer parts and the two groupings give genuinely different octonions. Treat the parenthesization of a product of three or more values as part of your data, just like the order of the values. Things that silently pick a grouping for you, such as folding an iterator into a product, are the place bugs come from.

## What it is not

- **Not a drop-in rotation type.** Quaternions represent 3D rotations because composing them is associative. Octonions are not, so unit octonions do not compose into a rotation group the same way.
- **Not a matrix.** No 8x8 matrix reproduces octonion multiplication for every pair of values at once, because matrix multiplication is always associative.

## Useful as a primitive for

- **7D cross product**: for two octonions with zero real part, the imaginary part of `a * b` is their 7-dimensional cross product. 3 and 7 are the only dimensions where a cross product like this exists.
- **Unit 7-sphere**: unit octonions are points on the 7-sphere and stay there under multiplication and inversion.
- **Non-associative structures**: a concrete, well-behaved test case for any system where the grouping of operations changes the outcome.
