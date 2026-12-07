# octonion

Octonions for Rust, plus the rest of the Cayley–Dickson family (complex numbers, quaternions, sedenions), with the type system tracking exactly which algebraic laws each one keeps.

`no_std`, no required dependencies, and no `unsafe` outside the optional `bytemuck` impls.

```rust
use octonion::prelude::*;

let a: Octonion<f64> = Octonion::from([1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0]);
let e3 = Octonion::<f64>::basis(3);

let b = 2.0 * a * e3 + a / 4.0;
println!("{b}");
assert!((a.ln().exp() - a).norm() < 1e-12);
assert!(((a * e3) / e3 - a).norm() < 1e-12);
```

## The family

| Type | Scalars | Commutative | Associative | Alternative | Norm multiplies | Division |
|---|---|---|---|---|---|---|
| `T` (real) | 1 | ✅ | ✅ | ✅ | ✅ | ✅ |
| `Complex<T>` | 2 | ✅ | ✅ | ✅ | ✅ | ✅ |
| `Quaternion<T>` | 4 | ❌ | ✅ | ✅ | ✅ | ✅ |
| `Octonion<T>` | 8 | ❌ | ❌ | ✅ | ✅ | ✅ |
| `Sedenion<T>` | 16 | ❌ | ❌ | ❌ | ❌ | ❌ |
| `SplitComplex<T>` | 2 | ✅ | ✅ | ✅ | ✅ | ❌ |
| `SplitQuaternion<T>` | 4 | ❌ | ✅ | ✅ | ✅ | ❌ |
| `SplitOctonion<T>` | 8 | ❌ | ❌ | ✅ | ✅ | ❌ |

Each is the previous one doubled: `Octonion<T>` is `CD<Quaternion<T>>`, a pair of quaternions. Each row is a trait (`Commutative`, `Associative`, `Alternative`, `Composition`, `Division`), implemented only where the law really holds, so generic code states what it needs and the compiler checks it. Asking for a law an algebra does not have is a compile error that says why:

```text
error[E0277]: Octonions are not associative: `(a * b) * c` and `a * (b * c)` can give different results
   = note: choose the grouping yourself with `xs.product_with(Bracketing::Left)`, `Bracketing::Right`, `Bracketing::Balanced` or a `Tree`
   = note: or work inside `artin(a, b, |x, y| ...)`: anything built from just two values associates there
```

Each doubling `CD<T, S>` carries a sign: `Minus` (the default) adds a unit that squares to `-1`, `Plus` one that squares to `+1`. The first doubling, directly over the scalar, is marked `Base<Minus>` or `Base<Plus>`. The aliases take care of that. The split algebras keep every law of their level, but their norm is indefinite, so nonzero values can have norm zero and multiply to zero. The type system knows: `Division` asks for a `Euclidean` norm over an `OrderedField`, so `/`, `norm`, `exp` and `ln` are not available on split types, while `inv()` works on any composition algebra and returns `None` for the null values.

```rust
use octonion::prelude::*;

let l = SplitOctonion::<i64>::basis(4);
assert_eq!(l * l, SplitOctonion::one());
assert_eq!((SplitOctonion::one() + l) * (SplitOctonion::one() - l), SplitOctonion::zero());
```

Scalars can be `f32`, `f64` or any signed integer. Integer octonions are exact, which makes them the right tool for checking identities.

## The multiplication table

`e0 = 1`, every `e_n` squares to `-1`, and distinct units multiply along these seven oriented lines of the Fano plane:

```text
(1 2 3)  (1 4 5)  (1 7 6)  (2 4 6)  (2 5 7)  (3 4 7)  (3 6 5)
```

`(a b c)` means `e_a e_b = e_c`, `e_b e_c = e_a`, `e_c e_a = e_b`, and reversing any pair flips the sign. This is the table Cayley–Dickson doubling produces with `(a, b)(c, d) = (ac - d̄b, da + bc̄)`, and the one on [Wikipedia's octonion page](https://en.wikipedia.org/wiki/Octonion). It is pinned by a test.

|     | e1 | e2 | e3 | e4 | e5 | e6 | e7 |
|---|---|---|---|---|---|---|---|
| **e1** | -1 | e3 | -e2 | e5 | -e4 | -e7 | e6 |
| **e2** | -e3 | -1 | e1 | e6 | e7 | -e4 | -e5 |
| **e3** | e2 | -e1 | -1 | e7 | -e6 | e5 | -e4 |
| **e4** | -e5 | -e6 | -e7 | -1 | e1 | e2 | e3 |
| **e5** | e4 | -e7 | e6 | -e1 | -1 | -e3 | e2 |
| **e6** | e7 | e4 | -e5 | -e2 | e3 | -1 | -e1 |
| **e7** | -e6 | e5 | e4 | -e3 | -e2 | e1 | -1 |

## What you get

- **Building**: `octonion(1.0, 2.0, ...)`, `quaternion(w, x, y, z)` and `complex(re, im)` infer the scalar, and so do the `const` constructors `Octonion::new(...)`, `Quaternion::new(...)` and `Complex::new(...)`; `ONE`, `ZERO`, `Quaternion::I`/`J`/`K` and `Octonion::E1`..`E7` are constants; `From<f64>` gives a real value.
- **Arithmetic**: `+ - *`, scalars mixed in from either side (`q + 1.0`, `2.0 * q`, `1.0 / q`), every operator on references too, `a / b` (that is `a * b⁻¹`) for division algebras, all the compound assignments, `Sum`, and `Product` only where the algebra is associative.
- **Structure**: `conj`, `re`, `im`, `norm_sqr` (the norm form `a·ā`, indefinite for split types), `norm`, `normalize`, `inv`, `dot`, `cross` (the 7D cross product on octonions, the 3D one on quaternions), `commutator`, `associator`.
- **Analysis**: `exp`, `ln`, `powf`, `pow`, `powi`. These are well defined for every power-associative algebra here, sedenions included.
- **Coordinates**: `a[i]` and `a[i] = x`, `to_array()`, `From<[T; 8]>` and back, `basis(n)`, `from_fn`. The layout is `#[repr(C)]` and matches `[T; 8]`. `Default` is `1`, the identity, not zero.
- **Formatting**: `Display` prints `1 + 2e₁ - e₃ - 3e₇`, `{:#}` prints `1 + 2*e1 - e3 - 3*e7`, and `Debug` prints `Octonion[1, 2, 0, -1, 0, 0, 0, -3]`. Width, fill, alignment, `+` and precision all work; terms that round to zero at the given precision are dropped.

```rust
use octonion::prelude::*;

let x = Octonion::<i64>::from([0, 1, 2, 0, 0, 0, 0, 0]);
let y = Octonion::<i64>::from([0, 0, 0, 0, 1, 0, 0, 1]);
let z = x.cross(y);
assert_eq!(z.dot(x), 0);
assert_eq!(z.dot(y), 0);
assert_eq!(x.to_string(), "e₁ + 2e₂");
```

## Grouping is data

With three or more distinct octonions, `(a * b) * c` and `a * (b * c)` are genuinely different values, not rounding noise. So the crate makes you say which grouping you mean:

```rust
use octonion::prelude::*;

let e = Octonion::<i64>::basis;
let xs = [e(1), e(2), e(4)];

let left = xs.product_with(Bracketing::Left).unwrap();
let right = xs.product_with(Bracketing::Right).unwrap();
assert_eq!(left, -right);

let custom = xs.product_with(Tree::parse("(a (b c))").unwrap()).unwrap();
assert_eq!(custom, right);

assert_eq!(Tree::count(5), 14);
for shape in Tree::all(3) {
    println!("{shape} = {}", xs.product_with(shape).unwrap());
}
```

`Tree` is a bracketing shape: parse it from text, build it from split points, enumerate all Catalan-many of them, or print it back.

Anything built from only two octonions does associate (Artin's theorem). `artin` gives you a scope where the type system knows that, so the plain `.product()` works again:

```rust
use octonion::prelude::*;

let a = Octonion::<i64>::from([1, 2, 0, 0, 3, 0, 0, 1]);
let b = Octonion::<i64>::from([0, 1, 0, -2, 0, 0, 1, 0]);
let p = artin(a, b, |x, y| [x, y, x * y, y, x].product().get());
assert_eq!(p, (((a * b) * (a * b)) * b) * a);
```

## E8

With the `e8` feature, `e8::IntegralOctonion` is the ring of Cayley integers: octonions whose coordinates are all whole or all halves, in a pattern that keeps products inside. Its points are the E8 lattice. It has 240 units, every norm is a whole number, it does exact division with remainder, and it can round any point of space to the nearest lattice point (the E8 quantizer).

There are 7 ways to choose which half-integer points count, the 7 maximal orders, and all of them are available as `e8::Integral<Order1>` through `Integral<Order7>`. `IntegralOctonion` is `Integral<Order1>`, the one whose quaternion half is the Hurwitz quaternions.

```rust,ignore
use octonion::e8::IntegralOctonion;
use octonion::prelude::*;

assert_eq!(IntegralOctonion::units().count(), 240);
let q = IntegralOctonion::nearest(octonion(0.4, 0.6, 0.45, 0.55, 0.1, 0.0, -0.1, 0.0)).unwrap();
assert_eq!(q.to_string(), "½(1 + e₁ + e₂ + e₃)");
```

## Features

| Feature | Default | What it does |
|---|---|---|
| `std` | yes | `norm`, `normalize`, `exp`, `ln`, `powf` via the standard library's float functions |
| `libm` | no | the same functions under `no_std`, via the `libm` crate |
| `e8` | no | `e8::IntegralOctonion`: the Cayley integers, whose points are the E8 lattice, in any of its 7 maximal orders |
| `bytemuck` | no | `Pod` and `Zeroable` for every type, so `bytemuck::cast_slice` views `&[Octonion<f32>]` as `&[f32]` (and back) with no copy, for GPU buffers and ML tensors |

With neither, everything except those functions still works, and calling one tells you which feature to turn on.

## What octonions are not

- **Not a rotation type.** Unit quaternions compose into 3D rotations because they associate. Unit octonions do not form a group under multiplication, so they do not compose the same way.
- **Not a matrix.** No 8×8 matrix reproduces octonion multiplication for all pairs, because matrix multiplication always associates.

## Background

- [Octonion](https://en.wikipedia.org/wiki/Octonion): the algebra itself, its multiplication table and the Fano plane mnemonic.
- [Cayley–Dickson construction](https://en.wikipedia.org/wiki/Cayley%E2%80%93Dickson_construction): the doubling `CD<T, S>` implements, and which law each step loses.
- [Hurwitz's theorem](https://en.wikipedia.org/wiki/Hurwitz%27s_theorem_%28composition_algebras%29): why the norm multiplies in dimensions 1, 2, 4 and 8 and nowhere else, so sedenions lose it.
- [Alternative algebra](https://en.wikipedia.org/wiki/Alternative_algebra#Properties): the law octonions keep, and Artin's theorem behind `artin`.
- [Split-octonion](https://en.wikipedia.org/wiki/Split-octonion): what `Plus` doublings give, and why their norm allows zero divisors.
- [Sedenion](https://en.wikipedia.org/wiki/Sedenion): the first algebra past the octonions, and where zero divisors start.
- [Seven-dimensional cross product](https://en.wikipedia.org/wiki/Seven-dimensional_cross_product): what `cross` computes on octonions.
- [E8 lattice](https://en.wikipedia.org/wiki/E8_lattice): the lattice the `e8` feature's integral octonions form.

## License

MIT
