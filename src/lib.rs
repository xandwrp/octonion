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

pub type Complex<T> = CD<T>;
pub type Quaternion<T> = CD<CD<T>>;
pub type Octonion<T> = CD<CD<CD<T>>>;
pub type Sedenion<T> = CD<CD<CD<CD<T>>>>;
