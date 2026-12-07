use core::fmt::Debug;
use core::ops::{Add, Div, Mul, Neg, Sub};

use crate::algebra::{Algebra, Coords};
use crate::level::{CayleyDickson, Reals};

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

#[diagnostic::on_unimplemented(
    message = "`{Self}` has no exact division, so inverses are not available",
    label = "this needs scalars that can divide",
    note = "build the algebra over `f32` or `f64` to get `inv()`, e.g. `Octonion<f64>`"
)]
pub trait Field: Scalar + Div<Output = Self> {}

macro_rules! scalar {
    ($($t:ty => $zero:expr, $one:expr);* $(;)?) => {$(
        impl Scalar for $t {
            const ZERO: Self = $zero;
            const ONE: Self = $one;
        }

        impl Algebra for $t {
            type Scalar = $t;

            fn from_re(s: Self::Scalar) -> Self {
                s
            }

            fn re(&self) -> Self::Scalar {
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

        impl Coords for $t {
            const DIM: usize = 1;

            fn from_fn(mut f: impl FnMut(usize) -> Self::Scalar) -> Self {
                f(0)
            }

            fn coeff(&self, i: usize) -> Self::Scalar {
                assert!(i == 0, "coefficient index {i} is out of range: a scalar only has index 0");
                *self
            }
        }

        impl CayleyDickson for $t {
            type Level = Reals;
        }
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

#[diagnostic::on_unimplemented(
    message = "`{Self}` has no square root, exponential or logarithm here",
    label = "this needs real-valued scalars with transcendental functions",
    note = "use `f32` or `f64`, with the `std` feature (on by default) or the `libm` feature under `no_std`"
)]
pub trait Real: Field + PartialOrd {
    const PI: Self;

    fn sqrt(self) -> Self;
    fn exp(self) -> Self;
    fn ln(self) -> Self;
    fn sin(self) -> Self;
    fn cos(self) -> Self;
    fn atan2(self, x: Self) -> Self;
}

#[cfg(feature = "std")]
macro_rules! real {
    ($($t:ident),*) => {$(
        impl Real for $t {
            const PI: Self = core::$t::consts::PI;

            fn sqrt(self) -> Self {
                $t::sqrt(self)
            }

            fn exp(self) -> Self {
                $t::exp(self)
            }

            fn ln(self) -> Self {
                $t::ln(self)
            }

            fn sin(self) -> Self {
                $t::sin(self)
            }

            fn cos(self) -> Self {
                $t::cos(self)
            }

            fn atan2(self, x: Self) -> Self {
                $t::atan2(self, x)
            }
        }
    )*};
}

#[cfg(feature = "std")]
real!(f32, f64);

#[cfg(all(not(feature = "std"), feature = "libm"))]
impl Real for f32 {
    const PI: Self = core::f32::consts::PI;

    fn sqrt(self) -> Self {
        libm::sqrtf(self)
    }

    fn exp(self) -> Self {
        libm::expf(self)
    }

    fn ln(self) -> Self {
        libm::logf(self)
    }

    fn sin(self) -> Self {
        libm::sinf(self)
    }

    fn cos(self) -> Self {
        libm::cosf(self)
    }

    fn atan2(self, x: Self) -> Self {
        libm::atan2f(self, x)
    }
}

#[cfg(all(not(feature = "std"), feature = "libm"))]
impl Real for f64 {
    const PI: Self = core::f64::consts::PI;

    fn sqrt(self) -> Self {
        libm::sqrt(self)
    }

    fn exp(self) -> Self {
        libm::exp(self)
    }

    fn ln(self) -> Self {
        libm::log(self)
    }

    fn sin(self) -> Self {
        libm::sin(self)
    }

    fn cos(self) -> Self {
        libm::cos(self)
    }

    fn atan2(self, x: Self) -> Self {
        libm::atan2(self, x)
    }
}
