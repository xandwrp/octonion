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
    const DIM: usize;

    fn from_fn(f: impl FnMut(usize) -> Self::Scalar) -> Self;
    fn coeff(&self, i: usize) -> Self::Scalar;
    fn conj(self) -> Self;
    fn norm_sqr(self) -> Self::Scalar;
    fn scale(self, s: Self::Scalar) -> Self;

    fn zero() -> Self {
        Self::from_fn(|_| Self::Scalar::ZERO)
    }

    fn one() -> Self {
        Self::from_re(Self::Scalar::ONE)
    }

    fn from_re(s: Self::Scalar) -> Self {
        Self::from_fn(|i| if i == 0 { s } else { Self::Scalar::ZERO })
    }

    fn basis(n: usize) -> Self {
        assert!(n < Self::DIM, "basis index {n} out of range for dimension {}", Self::DIM);
        Self::from_fn(|i| if i == n { Self::Scalar::ONE } else { Self::Scalar::ZERO })
    }

    fn re(&self) -> Self::Scalar {
        self.coeff(0)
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
}

pub trait PowerAssociative: Algebra {}

pub trait Alternative: PowerAssociative {}

pub trait Associative: Alternative {}

pub trait Commutative: Algebra {}

pub trait Real: Associative + Commutative + Composition {}

pub trait Composition: Algebra {}

pub trait Division: Composition {
    fn inv(self) -> Option<Self>;
}

impl<A> Division for A
where
    A: Composition,
    A::Scalar: Field,
{
    fn inv(self) -> Option<Self> {
        let n = self.norm_sqr();
        if n == A::Scalar::ZERO {
            None
        } else {
            Some(self.conj().scale(A::Scalar::ONE / n))
        }
    }
}
