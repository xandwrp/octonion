# Type-level design: aliases, the sign parameter, operator errors

## The law ladder in one paragraph

`CD<T, S = Minus>` is one Cayley–Dickson doubling. Laws (`Commutative`, `Associative`, `Alternative`, `PowerAssociative`, `Composition`) come from `CayleyDickson::Level` through blanket impls in `src/level.rs`, and depend only on how many doublings deep a type is, not on the signs. `Euclidean` is implemented directly: on the scalars and on `CD<T, Minus>` and `CD<T, Base<Minus>>` when `T: Euclidean`. `Division` is `Composition<Scalar: OrderedField> + Euclidean`. So split types (any `Plus` anywhere) keep their level's laws but never get `Division`, `norm`, `exp` or `ln`.

## Things that were tried and do not work

- **Making `Octonion<Complex<f64>>` a compile error with a projection alias** (`type Octonion<T> = CD<CD<CD<<T as Base>::Me>>>`). It rejects the bad type, but breaks inference everywhere the parameter is elided: `let a: Octonion<f64> = Octonion::from([..])` fails with E0284 "cannot satisfy `<_ as Base>::Me == _`". That is the README's first line, so the aliases stay plain. The `Base` sign below gets most of the benefit without a projection.
- **Bare `CD::from_halves(a, b)`.** Default type parameters are not used for inference in expressions, so `S` is unresolved (E0282). Go through an alias (`Complex::new`) or annotate the binding (`let x: CD<Sedenion<i64>> = CD::from_halves(..)`).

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

## Why the first doubling's sign is `Base<Minus>`, not `Minus`

Every algebra is the one type `CD`, so per-size inherent impls (`new`, `I`, `E1`, `to_array`) all sit on `CD`. With plain signs everywhere, `Quaternion<?T>` is `CD<CD<?T, Minus>, Minus>`, and the octonion impl `CD<CD<CD<U, A>, B>, C>` matches it with `?T = CD<U, A>`. Rust can't rule that out, so `Quaternion::new(1.0, 2.0, 3.0, 4.0)` failed with E0034 "multiple applicable items", even with an annotated binding, because the path is resolved before the expected type is used.

The fix is in the type, not the call site. The doubling directly over the scalar uses `Base<Minus>` (or `Base<Plus>` for split-complex), and the size impls are written as `CD<T, Base<A>>`, `CD<CD<T, Base<A>>, B>`, `CD<CD<CD<T, Base<A>>, B>, C>` with `A, B, C: sealed::Layer`. Only `Minus` and `Plus` are `Layer`. To match `Quaternion<?T> = CD<CD<?T, Base<Minus>>, Minus>`, the octonion impl would need `B = Base<Minus>`. rustc checks impl bounds while it probes for methods, sees that `Base<Minus>: Layer` is false, and drops the candidate. The shallower impls were already ruled out by `T: Scalar`. So exactly one `new` applies, and the scalar is inferred from the arguments or from context:

- `Complex::new`, `Quaternion::new`, `Octonion::new` and the split versions all infer. So do `let i: Complex<f64> = Complex::I` and `let q: Quaternion<i64> = Quaternion::I`. `tests/api.rs` `new_infers_the_scalar` pins this.
- Side effect: `Octonion<Complex<f64>>` is no longer the same type as `Sedenion<f64>`, because its inner layers carry `Base` where `Sedenion` has `Minus`. It still compiles, as a sedenion-shaped algebra without the sedenion's inherent items. To double past sixteen, use `CD<Sedenion<T>>`, which takes a plain `Minus` or `Plus`.
- `CD<f64>` (default `Minus` directly over a scalar) is also a valid but separate type from `Complex<f64>`, with no `new`. Nothing in the crate builds it.
- Proven out first in a 40-line standalone model before touching the crate. If a future rustc stopped checking impl bounds during method probing, `new_infers_the_scalar` would stop compiling.

`ZERO` and `ONE` are associated consts on the `Algebra` trait, not inherent, so there was never any ambiguity for them. To make that possible, `Scalar: Algebra<Scalar = Self>` (a scalar is the 1-dimensional algebra over itself) and the scalars' own zero/one come from the same trait.
