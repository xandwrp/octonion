# Changelog

## 0.2.0 (unreleased)

A rewrite. 0.1 had one octonion type over `f64`. 0.2 is generic over the scalar and covers the whole Cayley–Dickson family, with the algebraic laws each algebra keeps tracked in the type system.

### Added

- `Complex<T>`, `Quaternion<T>`, `Octonion<T>` and `Sedenion<T>`, all built from one doubling type `CD<T, S>`, with `f32`, `f64` or any signed integer as the scalar. Integer scalars are exact.
- Split algebras: `SplitComplex<T>`, `SplitQuaternion<T>` and `SplitOctonion<T>`, built by doubling with `Plus` (the new unit squares to `+1`).
- The laws as traits: `Commutative`, `Associative`, `Alternative`, `PowerAssociative`, `Composition`, `Euclidean` and `Division`. A trait is implemented only where its law holds, and asking for a missing one gives a compile error that names the law.
- Grouping as data: `Bracketing`, `Tree` (parse, enumerate, count), and `product_with` on slices. `product()` is only available where the algebra is associative, or inside an `artin` scope.
- `norm`, `normalize`, `inv`, `exp`, `ln`, `powf`, `pow`, `powi`, `dot`, `cross` (the 7D cross product on octonions), `commutator` and `associator`. They stay accurate across the whole float range, including where `norm_sqr` itself would overflow.
- Constructors: `octonion(..)`, `quaternion(..)` and `complex(..)`. Also `Octonion::<T>::new(..)` (which is `const`), `ZERO`, `ONE`, `Quaternion::I`/`J`/`K` and `Octonion::E1`..`E7`.
- Operators: scalars from either side (`2.0 * q`, `q + 1.0`, `1.0 / q`), operations on references, `a[i]` indexing, `Sum`, and `Product` where the algebra is associative.
- `Display` as `1 + 2e₁ - e₃` (or `{:#}` for ASCII), and a flat `Debug` like `Octonion[1, 2, ...]`.
- `octonion::prelude`.
- Features: `std` (default) and `libm` for `norm`/`exp`/`ln` without the standard library, and `bytemuck` for zero-copy casts between `&[Octonion<f32>]` and `&[f32]`.

### Removed: E8 and the integral octonions

0.1's `e8` feature, with `IntegralOctonion` (the Cayley integers, the E8 lattice, its 240 units, and half-integer coordinates through `H`, `half(..)` and `is_root()`), is **not** in 0.2, and nothing replaces it yet. If you used it, stay on 0.1 for now. Plain `Octonion<i64>` covers integer coordinates, but not the half-integer points that make up the rest of E8.

### Migrating from 0.1

| 0.1 | 0.2 |
|---|---|
| `Octonion` | `Octonion<f64>` |
| `Octonion::new(a0, .., a7)` | `octonion(a0, .., a7)` or `Octonion::<f64>::new(a0, .., a7)` |
| `Octonion::from_array(a)` | `Octonion::from(a)` |
| `x.to_array()`, `x.coeff(i)`, `x.conj()`, `x.norm_sqr()`, `x.is_zero()` | unchanged |
| `x.real()` | `x.re()` |
| `x.try_inverse()` | `x.inv()` |
| `Octonion::ZERO`, `ONE`, `E1`..`E7` | unchanged, with the type inferred from context |
| `From<f64>`, `Mul<f64>`, `Div<f64>` | unchanged |
| `OctoExpr`, `Paren` (`alloc` feature) | `Bracketing`, `Tree` and `product_with`, which do not allocate |
| `mul_direct`, `mul_simd_avx`, `mul_batch`, `simd` | `a * b`. Octonion multiplication now compiles to the same speed as a hand-written flat version |
| `x.as_quaternion()`, `QuaternionView` | `Quaternion<T>` is its own type now; `x.0` and `x.1` are the two quaternion halves of an octonion |
| `IntegralOctonion`, the `e8` feature | removed, see above |

The `alloc` and `e8` features no longer exist. A dependency that enables either of them fails to resolve until it is removed from the dependency's `features` list.

### Fixed in 0.2 before release

These were found by an audit of the 0.2 rewrite:

- `norm`, `inv`, `/` and `normalize` returned zero, infinity or `None` for about half of all representable `f64` octonions, and for `f32` octonions past about `1e19`.
- `im()` gave NaN when the real part was infinite, which broke `exp` and `ln` there.
- `exp` of a real number above about 709 gave NaN instead of infinity.
- Integer `pow` overflowed one squaring past the answer, and `Display` overflowed on `i8::MIN`-style coefficients.
- Composition algebras over any field were marked `Division`, including split algebras, which have zero divisors.
- `Default` was zero. It is now the identity, so a `#[derive(Default)]` rotation starts as no rotation.
