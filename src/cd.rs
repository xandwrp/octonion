use core::ops::{Add, Mul, Neg, Sub};

use crate::algebra::{
    Algebra, Alternative, Associative, Commutative, Composition, PowerAssociative, Real,
};
use crate::scalar::Scalar;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, Default)]
pub struct CD<T>(pub T, pub T);

impl<T: Algebra> Algebra for CD<T> {
    type Scalar = T::Scalar;
    const DIM: usize = 2 * T::DIM;

    fn from_fn(mut f: impl FnMut(usize) -> Self::Scalar) -> Self {
        let a = T::from_fn(&mut f);
        let b = T::from_fn(|i| f(i + T::DIM));
        CD(a, b)
    }

    fn coeff(&self, i: usize) -> Self::Scalar {
        if i < T::DIM {
            self.0.coeff(i)
        } else {
            self.1.coeff(i - T::DIM)
        }
    }

    fn conj(self) -> Self {
        CD(self.0.conj(), -self.1)
    }

    fn norm_sqr(self) -> Self::Scalar {
        self.0.norm_sqr() + self.1.norm_sqr()
    }

    fn scale(self, s: Self::Scalar) -> Self {
        CD(self.0.scale(s), self.1.scale(s))
    }
}

impl<T: Algebra> Add for CD<T> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        CD(self.0 + rhs.0, self.1 + rhs.1)
    }
}

impl<T: Algebra> Sub for CD<T> {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        CD(self.0 - rhs.0, self.1 - rhs.1)
    }
}

impl<T: Algebra> Neg for CD<T> {
    type Output = Self;

    fn neg(self) -> Self {
        CD(-self.0, -self.1)
    }
}

impl<T: Algebra> Mul for CD<T> {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        let CD(a, b) = self;
        let CD(c, d) = rhs;
        CD(a * c - d.conj() * b, d * a + b * c.conj())
    }
}

impl<T: PowerAssociative> PowerAssociative for CD<T> {}
impl<T: Associative> Alternative for CD<T> {}
impl<T: Associative + Commutative> Associative for CD<T> {}
impl<T: Real> Commutative for CD<T> {}
impl<T: Associative + Composition> Composition for CD<T> {}

macro_rules! arrays {
    ($($n:literal => $ty:ty),* $(,)?) => {$(
        impl<T: Scalar + Algebra<Scalar = T>> From<[T; $n]> for $ty {
            fn from(v: [T; $n]) -> Self {
                Self::from_fn(|i| v[i])
            }
        }

        impl<T: Scalar + Algebra<Scalar = T>> From<$ty> for [T; $n] {
            fn from(x: $ty) -> Self {
                core::array::from_fn(|i| x.coeff(i))
            }
        }
    )*};
}

arrays! {
    2 => CD<T>,
    4 => CD<CD<T>>,
    8 => CD<CD<CD<T>>>,
    16 => CD<CD<CD<CD<T>>>>,
}
