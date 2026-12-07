#![no_std]
#![forbid(unsafe_code)]

mod algebra;
mod cd;
mod scalar;

pub use algebra::{
    Algebra, Alternative, Associative, Commutative, Composition, Division, PowerAssociative, Real,
};
pub use cd::CD;
pub use scalar::{Field, Scalar};

pub type Complex<T> = CD<T>;
pub type Quaternion<T> = CD<CD<T>>;
pub type Octonion<T> = CD<CD<CD<T>>>;
pub type Sedenion<T> = CD<CD<CD<CD<T>>>>;
