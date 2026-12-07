#![doc = include_str!("../README.md")]
#![warn(missing_docs)]
#![no_std]
#![forbid(unsafe_code)]

#[cfg(feature = "std")]
extern crate std;

mod algebra;
mod artin;
mod bracket;
mod cd;
mod level;
mod ops;
mod scalar;

pub use algebra::{
    Algebra, Alternative, Associative, Commutative, Composition, Coords, Division,
    PowerAssociative,
};
pub use artin::{Span, artin};
pub use bracket::{BracketError, Bracketing, MAX_OPERANDS, Products, Tree, Trees};
pub use cd::CD;
pub use level::{
    AlternativeLevel, AssociativeLevel, Beyond, CayleyDickson, CommutativeLevel, Complexes,
    CompositionLevel, Level, Octonions, PowerAssociativeLevel, Quaternions, Reals, Sedenions,
};
pub use scalar::{Field, Real, Scalar};

/// Complex numbers: 2 coordinates, commutative and associative.
pub type Complex<T> = CD<T>;
/// Quaternions: 4 coordinates, associative but not commutative.
pub type Quaternion<T> = CD<CD<T>>;
/// Octonions: 8 coordinates, alternative but not associative. The largest
/// algebra here with a multiplicative norm and inverses.
pub type Octonion<T> = CD<CD<CD<T>>>;
/// Sedenions: 16 coordinates, only power-associative. Nonzero sedenions can
/// multiply to zero.
pub type Sedenion<T> = CD<CD<CD<CD<T>>>>;
