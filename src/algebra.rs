use core::fmt::Debug;
use core::ops::{Add, Mul, Neg, Sub};

use crate::scalar::{Field, Scalar};

pub trait Algebra:
    Copy
    + PartialEq
    + Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Neg<Output = Self>
    + Mul<Output = Self>
{
    type Scalar: Scalar;

    fn from_re(s: Self::Scalar) -> Self;
    fn re(&self) -> Self::Scalar;
    fn conj(self) -> Self;
    fn norm_sqr(self) -> Self::Scalar;
    fn scale(self, s: Self::Scalar) -> Self;

    fn zero() -> Self {
        Self::from_re(Self::Scalar::ZERO)
    }

    fn one() -> Self {
        Self::from_re(Self::Scalar::ONE)
    }

    fn im(self) -> Self {
        self - Self::from_re(self.re())
    }

    fn is_zero(&self) -> bool {
        *self == Self::zero()
    }

    fn commutator(self, rhs: Self) -> Self {
        self * rhs - rhs * self
    }

    fn associator(self, b: Self, c: Self) -> Self {
        (self * b) * c - self * (b * c)
    }

    fn inv(self) -> Option<Self>
    where
        Self: Division,
    {
        let n = self.norm_sqr();
        if n == Self::Scalar::ZERO {
            None
        } else {
            Some(self.conj().scale(Self::Scalar::ONE / n))
        }
    }
}

pub trait Coords: Algebra {
    const DIM: usize;

    fn from_fn(f: impl FnMut(usize) -> Self::Scalar) -> Self;
    fn coeff(&self, i: usize) -> Self::Scalar;

    fn basis(n: usize) -> Self {
        assert!(
            n < Self::DIM,
            "basis index {n} is out of range: this algebra has units 0 to {}",
            Self::DIM - 1
        );
        Self::from_fn(|i| if i == n { Self::Scalar::ONE } else { Self::Scalar::ZERO })
    }
}

#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be power-associative",
    label = "powers of a single value may depend on grouping here",
    note = "implement `PowerAssociative` only if `(a * a) * a == a * (a * a)` for every `a`"
)]
pub trait PowerAssociative: Algebra {}

#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be alternative",
    label = "`(a * a) * b` and `a * (a * b)` may differ here",
    note = "implement `Alternative` only if any product of two values gives the same result however it is grouped"
)]
pub trait Alternative: PowerAssociative {}

#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be associative",
    label = "`(a * b) * c` and `a * (b * c)` may differ here",
    note = "pick a grouping explicitly with `product_with(Bracketing::Left)` or a `Tree`"
)]
pub trait Associative: Alternative {}

#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be commutative",
    label = "`a * b` and `b * a` may differ here",
    note = "`commutator(a, b)` measures the difference"
)]
pub trait Commutative: Algebra {}

#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to preserve the norm",
    label = "`|a * b|` may differ from `|a| * |b|` here, and nonzero values may multiply to zero",
    note = "implement `Composition` only if `(a * b).norm_sqr() == a.norm_sqr() * b.norm_sqr()` for every `a` and `b`"
)]
pub trait Composition: Algebra {}

pub trait Division: Composition<Scalar: Field> {}

impl<A: Composition<Scalar: Field>> Division for A {}
