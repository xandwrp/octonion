# Type-level design: aliases, the sign parameter, operator errors

## The law ladder in one paragraph

`CD<T, S = Minus>` is one Cayley–Dickson doubling. Laws (`Commutative`, `Associative`, `Alternative`, `PowerAssociative`, `Composition`) come from `CayleyDickson::Level` through blanket impls in `src/level.rs`, and depend only on how many doublings deep a type is, not on the signs. `Euclidean` is implemented directly: on the scalars and on `CD<T, Minus>` when `T: Euclidean`. `Division` is `Composition<Scalar: OrderedField> + Euclidean`. So split types (any `Plus` anywhere) keep their level's laws but never get `Division`, `norm`, `exp` or `ln`.

## Things that were tried and do not work

- **Making `Octonion<Complex<f64>>` a compile error with a projection alias** (`type Octonion<T> = CD<CD<CD<<T as Base>::Me>>>`). It rejects the bad type, but breaks inference everywhere the parameter is elided: `let a: Octonion<f64> = Octonion::from([..])` fails with E0284 "cannot satisfy `<_ as Base>::Me == _`". That is the README's first line, so the aliases stay plain and the limitation is documented on `Complex`.
- **Bare `CD::from_halves(a, b)`.** Default type parameters are not used for inference in expressions, so `S` is unresolved (E0282). Go through an alias (`Complex::<i64>::new`) or annotate the binding (`let x: CD<Sedenion<i64>> = CD::from_halves(..)`).

## Misleading error: `a / a` on a non-division type over a float

For `SplitOctonion<f64>` or `Sedenion<f64>`, `a / a` reports `E0308 expected f64, found CD<..>` instead of the `Division` diagnostic. rustc discards the `Div<Self>` impl because its `Self: Division` bound fails, and only `Div<f64>` (scalar division) remains, so it coerces the right-hand side to `f64`. Over integer scalars there is no `Div<i64>` impl, so the real diagnostic shows. `a.inv()` always shows the good message. Removing the scalar `Div` impls would fix the message but lose `a / 2.0`, so it stays.

## How to check

`tests/split.rs` checks the split signature, the multiplicative indefinite norm, alternativity/Moufang over exact `i64`, zero divisors and `inv() == None` on null values. The `compile_fail` doctests on `SplitOctonion` check that `/` and `norm` are rejected.

## Why the `bytemuck` impls are sound

`src/pod.rs` is the only `unsafe` in the crate (`#![deny(unsafe_code)]` at the root, one `#![allow]` in that module, compiled only with the `bytemuck` feature). It declares `Pod` and `Zeroable` for `CD<T, S>` when `T` is. That holds because:

- `CD<T, S>` is `#[repr(C)]` with fields `T`, `T`, `PhantomData<S>`. Two fields of one type never need padding between them (a type's size is a multiple of its alignment), and the `PhantomData` is zero-sized with alignment 1, so there is no padding anywhere.
- Every field is itself `Pod`: `T` by the bound, `PhantomData<S>` by bytemuck's own impl (`S: Sign` is `'static`).
- Any bit pattern is a valid `CD` when it is a valid pair of `T`, since there are no invariants on the coordinates.

`tests/bytemuck.rs` checks the casts round-trip, keep the same address, and that a buffer whose length is not a multiple of the dimension is refused.

## Inherent items shared between sizes need the scalar named

Every algebra is the one type `CD`, so per-size inherent impls (`impl CD<CD<T, A>, B> { fn new(w, x, y, z) }` for quaternions, and so on) all sit on `CD`. When an expression leaves the scalar out, as in `Quaternion::new(1.0, 2.0, 3.0, 4.0)`, the type is `CD<CD<?T>>`. The octonion impl `CD<CD<CD<U>>>` also matches it with `?T = CD<U>`, so rustc reports E0034 "multiple applicable items". This holds even with an annotated binding (`let q: Quaternion<f64> = Quaternion::new(..)`), because the path is resolved before the expected type is used. The `T: Scalar` bound does rule out the *shallower* impls (complex for a quaternion), just not the deeper ones.

What the crate does about it:

- A name that exists in only one size is fine: `Octonion::E1`..`E7`, `Quaternion::J`, `Quaternion::K`, and `Quaternion::I` (octonions have no `I`). `Complex::I` needs `Complex::<f64>::I`.
- `ZERO` and `ONE` are associated consts on the `Algebra` trait, not inherent, so there is exactly one item and the type comes from context: `let q: Quaternion<f64> = Quaternion::ONE` works. To make that possible, `Scalar: Algebra<Scalar = Self>` (a scalar is the 1-dimensional algebra over itself) and the scalars' own zero/one come from the same trait.
- `new` is per size and needs the scalar (`Quaternion::<f64>::new`). The free functions `complex`, `quaternion` and `octonion` always infer.
