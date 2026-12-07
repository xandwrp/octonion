use core::fmt::Debug;
use core::ops::{Add, Div, Mul, Neg, Sub};

use crate::algebra::{
    Algebra, Alternative, Associative, Commutative, Composition, PowerAssociative, Real,
};

pub trait Scalar:
    Copy
    + PartialEq
    + Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
{
    const ZERO: Self;
    const ONE: Self;
}

pub trait Field: Scalar + Div<Output = Self> {}

macro_rules! scalar {
    ($($t:ty => $zero:expr, $one:expr);* $(;)?) => {$(
        impl Scalar for $t {
            const ZERO: Self = $zero;
            const ONE: Self = $one;
        }

        impl Algebra for $t {
            type Scalar = $t;
            const DIM: usize = 1;

            fn from_fn(mut f: impl FnMut(usize) -> Self::Scalar) -> Self {
                f(0)
            }

            fn coeff(&self, i: usize) -> Self::Scalar {
                assert!(i == 0, "coefficient index {i} out of range for a scalar");
                *self
            }

            fn conj(self) -> Self {
                self
            }

            fn norm_sqr(self) -> Self::Scalar {
                self * self
            }

            fn scale(self, s: Self::Scalar) -> Self {
                self * s
            }
        }

        impl PowerAssociative for $t {}
        impl Alternative for $t {}
        impl Associative for $t {}
        impl Commutative for $t {}
        impl Composition for $t {}
        impl Real for $t {}
    )*};
}

scalar! {
    i8 => 0, 1;
    i16 => 0, 1;
    i32 => 0, 1;
    i64 => 0, 1;
    i128 => 0, 1;
    isize => 0, 1;
    f32 => 0.0, 1.0;
    f64 => 0.0, 1.0;
}

impl Field for f32 {}
impl Field for f64 {}
