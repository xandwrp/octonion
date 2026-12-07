use core::fmt::Debug;
use core::ops::{Add, Div, Mul, Neg, Sub};

use crate::algebra::{Algebra, Coords, Euclidean};
use crate::level::{CayleyDickson, Reals};

/// A real number type for coordinates: `f32`, `f64`, or a signed integer.
///
/// A scalar is the one-dimensional algebra over itself, so its zero and one
/// are [`Algebra::ZERO`] and [`Algebra::ONE`]. Integer scalars give exact
/// arithmetic, which is how the crate's own tests check identities like
/// Moufang's without rounding. Overflow behaves like the integer type itself.
pub trait Scalar:
    Algebra<Scalar = Self>
    + Copy
    + PartialEq
    + Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
{
}

/// A [`Scalar`] with exact division: `f32` and `f64`. Needed for inverses.
#[diagnostic::on_unimplemented(
    message = "`{Self}` has no exact division, so inverses are not available",
    label = "this needs scalars that can divide",
    note = "build the algebra over `f32`, `f64` or your own exact field type, e.g. `Octonion<f64>`",
    note = "in generic code, require it with `where A::Scalar: Field`"
)]
pub trait Field: Scalar + Div<Output = Self> {
    #[doc(hidden)]
    #[inline]
    fn rescale(norm_sqr: Self) -> Option<Self> {
        let _ = norm_sqr;
        None
    }
}

macro_rules! scalar {
    ($($t:ty => $zero:expr, $one:expr);* $(;)?) => {$(
        impl Scalar for $t {}

        impl Algebra for $t {
            type Scalar = $t;

            const ZERO: Self = $zero;
            const ONE: Self = $one;

            #[inline]
            fn from_re(s: Self::Scalar) -> Self {
                s
            }

            #[inline]
            fn re(&self) -> Self::Scalar {
                *self
            }

            #[inline]
            fn conj(self) -> Self {
                self
            }

            #[inline]
            fn im(self) -> Self {
                $zero
            }

            #[inline]
            fn norm_sqr(self) -> Self::Scalar {
                self * self
            }

            #[inline]
            fn scale(self, s: Self::Scalar) -> Self {
                self * s
            }
        }

        impl Coords for $t {
            const DIM: usize = 1;

            #[inline]
            fn from_fn(mut f: impl FnMut(usize) -> Self::Scalar) -> Self {
                f(0)
            }

            #[inline]
            fn coeff_ref(&self, i: usize) -> &Self::Scalar {
                assert!(i == 0, "coefficient index {i} is out of range: a scalar only has index 0");
                self
            }

            #[inline]
            fn coeff_mut(&mut self, i: usize) -> &mut Self::Scalar {
                assert!(i == 0, "coefficient index {i} is out of range: a scalar only has index 0");
                self
            }
        }

        impl CayleyDickson for $t {
            type Level = Reals;
        }

        impl Euclidean for $t {}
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

/// A [`Field`] with an order, where a sum of squares is zero only when every term is.
///
/// `f32`, `f64`, or an exact type like the rationals. This is what makes a
/// [`Euclidean`] norm vanish only at zero, so [`Division`](crate::Division)
/// asks for it. Fields like the complex numbers or the integers mod a prime do
/// not qualify: over them even octonions have zero divisors.
#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be an ordered field",
    label = "a sum of squares might vanish over `{Self}`, so nonzero values might have no inverse",
    note = "implement `OrderedField` only if a sum of squares of `{Self}` values is zero only when every one is zero"
)]
pub trait OrderedField: Field + PartialOrd {}

impl OrderedField for f32 {}
impl OrderedField for f64 {}

macro_rules! float_field {
    ($($t:ident => $bits:ident, $exp:literal, $shift:literal);*) => {$(
        impl Field for $t {
            #[inline]
            fn rescale(norm_sqr: Self) -> Option<Self> {
                const SAFE: $t = $t::MIN_POSITIVE / $t::EPSILON;
                const BIAS: $bits = $t::MAX_EXP as $bits - 1;
                const UP: $t = $t::from_bits((BIAS + $exp) << $shift);
                const DOWN: $t = $t::from_bits((BIAS - $exp) << $shift);
                if norm_sqr > 1.0 / SAFE {
                    Some(DOWN)
                } else if norm_sqr < SAFE {
                    Some(UP)
                } else {
                    None
                }
            }
        }
    )*};
}

float_field! {
    f32 => u32, 100, 23;
    f64 => u64, 600, 52
}

/// A [`Field`] with a square root and transcendental functions, for
/// [`norm`](crate::Algebra::norm), [`exp`](crate::Algebra::exp) and
/// [`ln`](crate::Algebra::ln).
///
/// `f32` and `f64` get it from the standard library with the `std` feature
/// (on by default), or from the `libm` crate with the `libm` feature.
#[diagnostic::on_unimplemented(
    message = "`{Self}` has no square root, exponential or logarithm here",
    label = "this needs real-valued scalars with transcendental functions",
    note = "use `f32` or `f64`, with the `std` feature (on by default) or the `libm` feature under `no_std`"
)]
pub trait Real: OrderedField {
    /// π.
    const PI: Self;

    /// Square root.
    fn sqrt(self) -> Self;
    /// `e` to the power `self`.
    fn exp(self) -> Self;
    /// Natural logarithm.
    fn ln(self) -> Self;
    /// Sine, in radians.
    fn sin(self) -> Self;
    /// Cosine, in radians.
    fn cos(self) -> Self;
    /// The angle of the point `(x, self)`, in `[-π, π]`.
    fn atan2(self, x: Self) -> Self;
}

#[cfg(feature = "std")]
macro_rules! real {
    ($($t:ident),*) => {$(
        impl Real for $t {
            const PI: Self = core::$t::consts::PI;

            #[inline]
            fn sqrt(self) -> Self {
                $t::sqrt(self)
            }

            #[inline]
            fn exp(self) -> Self {
                $t::exp(self)
            }

            #[inline]
            fn ln(self) -> Self {
                $t::ln(self)
            }

            #[inline]
            fn sin(self) -> Self {
                $t::sin(self)
            }

            #[inline]
            fn cos(self) -> Self {
                $t::cos(self)
            }

            #[inline]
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

    #[inline]
    fn sqrt(self) -> Self {
        libm::sqrtf(self)
    }

    #[inline]
    fn exp(self) -> Self {
        libm::expf(self)
    }

    #[inline]
    fn ln(self) -> Self {
        libm::logf(self)
    }

    #[inline]
    fn sin(self) -> Self {
        libm::sinf(self)
    }

    #[inline]
    fn cos(self) -> Self {
        libm::cosf(self)
    }

    #[inline]
    fn atan2(self, x: Self) -> Self {
        libm::atan2f(self, x)
    }
}

#[cfg(all(not(feature = "std"), feature = "libm"))]
impl Real for f64 {
    const PI: Self = core::f64::consts::PI;

    #[inline]
    fn sqrt(self) -> Self {
        libm::sqrt(self)
    }

    #[inline]
    fn exp(self) -> Self {
        libm::exp(self)
    }

    #[inline]
    fn ln(self) -> Self {
        libm::log(self)
    }

    #[inline]
    fn sin(self) -> Self {
        libm::sin(self)
    }

    #[inline]
    fn cos(self) -> Self {
        libm::cos(self)
    }

    #[inline]
    fn atan2(self, x: Self) -> Self {
        libm::atan2(self, x)
    }
}
