#![cfg_attr(any(feature = "std", feature = "libm"), doc = include_str!("../README.md"))]
#![cfg_attr(
    not(any(feature = "std", feature = "libm")),
    doc = "Octonions and the Cayley–Dickson family. Build with the `std` or `libm` feature for the full guide and examples."
)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(missing_docs)]
#![no_std]
#![deny(unsafe_code)]

#[cfg(feature = "std")]
extern crate std;

#[cfg(all(feature = "std", feature = "libm"))]
use libm as _;

mod algebra;
mod artin;
mod bracket;
mod cd;
#[cfg(feature = "e8")]
pub mod e8;
mod level;
mod ops;
#[cfg(feature = "bytemuck")]
mod pod;
mod scalar;

pub use algebra::{
    Algebra, Alternative, Associative, Commutative, Composition, Coords, Division, Euclidean,
    PowerAssociative,
};
pub use artin::{Span, artin};
pub use bracket::{BracketError, Bracketing, MAX_OPERANDS, Products, Tree, Trees};
pub use cd::{Base, CD, Minus, Plus, Sign, complex, octonion, quaternion};
pub use level::{
    AlternativeLevel, AssociativeLevel, Beyond, CayleyDickson, CommutativeLevel, Complexes,
    CompositionLevel, Level, Octonions, PowerAssociativeLevel, Quaternions, Reals, Sedenions,
};
pub use scalar::{Field, OrderedField, Real, Scalar};

/// The names most code needs, without the generic ones (`Real`, `Field`, `Level`, ...)
/// that `use octonion::*` would also bring in.
///
/// The algebra types and constructors, the traits that carry the methods
/// ([`Algebra`], [`Coords`], [`Products`]), and the bracketing tools.
///
/// ```
/// use octonion::prelude::*;
/// let a = octonion(1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0);
/// let b = Octonion::E3 * a;
/// assert_eq!(b.re(), 0.0);
/// assert_eq!([a, b, a].product_with(Bracketing::Left).unwrap(), (a * b) * a);
/// ```
pub mod prelude {
    pub use crate::{
        Algebra, Bracketing, CD, Complex, Coords, Octonion, Products, Quaternion, Sedenion,
        SplitComplex, SplitOctonion, SplitQuaternion, Tree, artin, complex, octonion, quaternion,
    };
}

/// Complex numbers: 2 coordinates, commutative and associative.
///
/// `T` must be a scalar like `f64` or `i64`. Every alias here is nested
/// doubling, and the first doubling is marked [`Base`], so a scalar is the only
/// thing that fits in `T`. That is what lets `Quaternion::new(1, 2, 3, 4)` infer
/// its scalar. To go past the sedenions, double by hand: `CD<Sedenion<f64>>`.
pub type Complex<T> = CD<T, Base<Minus>>;
/// Quaternions: 4 coordinates, associative but not commutative.
pub type Quaternion<T> = CD<Complex<T>>;
/// [Octonions](https://en.wikipedia.org/wiki/Octonion): 8 coordinates, alternative but not associative. The largest
/// algebra here with a multiplicative norm and inverses.
pub type Octonion<T> = CD<Quaternion<T>>;
/// [Sedenions](https://en.wikipedia.org/wiki/Sedenion): 16 coordinates, only power-associative. Nonzero sedenions can
/// multiply to zero.
pub type Sedenion<T> = CD<Octonion<T>>;

/// Split-complex numbers: `a + b·j` with `j² = +1`. Commutative and associative,
/// with norm `a² - b²`.
pub type SplitComplex<T> = CD<T, Base<Plus>>;
/// Split-quaternions: quaternions doubled with `ℓ² = +1`, isomorphic to 2×2
/// real matrices. Associative, norm of signature (2, 2).
pub type SplitQuaternion<T> = CD<Complex<T>, Plus>;
/// [Split-octonions](https://en.wikipedia.org/wiki/Split-octonion): quaternions doubled with `ℓ² = +1`. Alternative, and the
/// norm still multiplies, but it has signature (4, 4), so there are zero
/// divisors and no `/`. `e₄` to `e₇` square to `+1`.
///
/// ```
/// use octonion::prelude::*;
/// let l = SplitOctonion::<i64>::basis(4);
/// assert_eq!(l * l, SplitOctonion::one());
/// assert_eq!((SplitOctonion::one() + l) * (SplitOctonion::one() - l), SplitOctonion::zero());
/// ```
///
/// Without a Euclidean norm there is no `/`, `norm`, `exp` or `ln`:
///
/// ```compile_fail
/// use octonion::*;
/// let a = SplitOctonion::<f64>::one();
/// let _ = a / a;
/// ```
///
/// ```compile_fail
/// use octonion::*;
/// let _ = SplitOctonion::<f64>::one().norm();
/// ```
pub type SplitOctonion<T> = CD<Quaternion<T>, Plus>;
