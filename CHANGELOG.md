# Changelog

## 0.2.0 (unreleased)

A rewrite. 0.1 had one octonion type over `f64`. 0.2 is generic over the scalar and covers the whole Cayley–Dickson family, with the algebraic laws each algebra keeps tracked in the type system.

### Added

- `Complex<T>`, `Quaternion<T>`, `Octonion<T>` and `Sedenion<T>`, all built from one doubling type `CD<T, S>`, with `f32`, `f64` or any signed integer as the scalar. Integer scalars are exact.
- Split algebras: `SplitComplex<T>`, `SplitQuaternion<T>` and `SplitOctonion<T>`, built by doubling with `Plus` (the new unit squares to `+1`).
- The laws as traits: `Commutative`, `Associative`, `Alternative`, `PowerAssociative`, `Composition`, `Euclidean` and `Division`. A trait is implemented only where its law holds, and asking for a missing one gives a compile error that names the law.
- Grouping as data: `Bracketing`, `Tree` (parse, enumerate, count), and `product_with` on slices. `product()` is only available where the algebra is associative, or inside an `artin` scope.
- `norm`, `normalize`, `inv`, `exp`, `ln`, `powf`, `pow`, `powi`, `dot`, `cross` (the 7D cross product on octonions), `commutator` and `associator`. They stay accurate across the whole float range, including where `norm_sqr` itself would overflow.
- Constructors: `octonion(..)`, `quaternion(..)` and `complex(..)`. Also `const` `Complex::new`, `Quaternion::new` and `Octonion::new`, which infer the scalar without a turbofish, `ZERO`, `ONE`, `Quaternion::I`/`J`/`K` and `Octonion::E1`..`E7`.
- Operators: scalars from either side (`2.0 * q`, `q + 1.0`, `1.0 / q`), operations on references, `a[i]` indexing, `Sum`, and `Product` where the algebra is associative.
- `Display` as `1 + 2e₁ - e₃` (or `{:#}` for ASCII), and a flat `Debug` like `Octonion[1, 2, ...]`.
- `octonion::prelude`.
- Features: `std` (default) and `libm` for `norm`/`exp`/`ln` without the standard library, and `bytemuck` for zero-copy casts between `&[Octonion<f32>]` and `&[f32]`.

### E8 rewritten, and 0.1's was wrong

The `e8` feature is back, with `e8::IntegralOctonion` rebuilt on top of `Octonion<i64>`. **0.1's version was not the E8 lattice.**

- 0.1 accepted points that were all whole numbers, or all halves with an odd-sum condition. That set is not closed under addition: `H + E1` fell outside it.
- It had only 16 units, where the Cayley integers have 240.

There are 7 maximal orders for this crate's multiplication table, and 0.2 has all of them: `e8::Integral<O>`, with `O` one of `Order1` to `Order7`. `IntegralOctonion` is `Integral<Order1>`, which contains the Hurwitz quaternions. `to_order` moves a point between orders when it is in both. For every order, the tests check the 240 units, closure under multiplication, and that the number of lattice points of norm 1 and 2 is exactly E8's (240 and 2160). New in 0.2: `nearest` (the E8 quantizer) and exact `div_rem`.

Changes from 0.1's API:

| 0.1 | 0.2 |
|---|---|
| `IntegralOctonion::new(..)` (doubled coordinates, panics) | `IntegralOctonion::from_doubled(octonion(..))`, which returns `Option` |
| `integer(..)` | `IntegralOctonion::from(octonion(..))` |
| `half(..)`, `H` | `from_doubled`. `½(1 + e₁ + ... + e₇)` is still a lattice point, but not every all-odd vector with sum ≡ 0 mod 4 is |
| `norm()`, `is_unit()`, `conj()`, `is_integer()`, `to_array()` | `norm()`, `is_unit()`, `conj()`, `is_integer()`, `doubled().to_array()` |
| `is_root()` (norm 2) | `norm() == 2` |
| `to_octonion()`, `try_from_octonion(..)` | `Octonion::<f64>::from(x)`, `IntegralOctonion::nearest(..)` |

### Migrating from 0.1

| 0.1 | 0.2 |
|---|---|
| `Octonion` | `Octonion<f64>` |
| `Octonion::new(a0, .., a7)` | the same, now generic: `Octonion::new(a0, .., a7)` or `octonion(a0, .., a7)` |
| `Octonion::from_array(a)` | `Octonion::from(a)` |
| `x.to_array()`, `x.coeff(i)`, `x.conj()`, `x.norm_sqr()`, `x.is_zero()` | unchanged |
| `x.real()` | `x.re()` |
| `x.try_inverse()` | `x.inv()` |
| `Octonion::ZERO`, `ONE`, `E1`..`E7` | unchanged, with the type inferred from context |
| `From<f64>`, `Mul<f64>`, `Div<f64>` | unchanged |
| `OctoExpr`, `Paren` (`alloc` feature) | `Bracketing`, `Tree` and `product_with`, which do not allocate |
| `mul_direct`, `mul_simd_avx`, `mul_batch`, `simd` | `a * b`. Octonion multiplication now compiles to the same speed as a hand-written flat version |
| `x.as_quaternion()`, `QuaternionView` | `Quaternion<T>` is its own type now; `x.0` and `x.1` are the two quaternion halves of an octonion |
| `IntegralOctonion` (`e8` feature) | rewritten, see above |

The `alloc` feature no longer exists. A dependency that enables it fails to resolve until it is removed from the dependency's `features` list.

### Fixed in 0.2 before release

These were found by an audit of the 0.2 rewrite:

- `norm`, `inv`, `/` and `normalize` returned zero, infinity or `None` for about half of all representable `f64` octonions, and for `f32` octonions past about `1e19`.
- `im()` gave NaN when the real part was infinite, which broke `exp` and `ln` there.
- `exp` of a real number above about 709 gave NaN instead of infinity.
- Integer `pow` overflowed one squaring past the answer, and `Display` overflowed on `i8::MIN`-style coefficients.
- Composition algebras over any field were marked `Division`, including split algebras, which have zero divisors.
- `Default` was zero. It is now the identity, so a `#[derive(Default)]` rotation starts as no rotation.
