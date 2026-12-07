use core::iter::{Product, Sum};
use core::ops::{AddAssign, Div, DivAssign, Mul, MulAssign, SubAssign};

use crate::algebra::{Algebra, Associative, Coords, Division, rescaled};
use crate::cd::CD;
use crate::scalar::Scalar;

impl<T: Coords> AddAssign for CD<T> {
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl<T: Coords> SubAssign for CD<T> {
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl<T: Coords> MulAssign for CD<T> {
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl<T: Coords> Div for CD<T>
where
    CD<T>: Division,
{
    type Output = Self;

    fn div(self, rhs: Self) -> Self {
        let (a, _, ka) = rescaled(self);
        let (b, n, kb) = rescaled(rhs);
        let one = <Self as Algebra>::Scalar::ONE;
        let q = (a * b.conj()).scale(one / n);
        if ka == kb { q } else { q.scale(kb).scale(one / ka) }
    }
}

impl<T: Coords> DivAssign for CD<T>
where
    CD<T>: Division,
{
    fn div_assign(&mut self, rhs: Self) {
        *self = *self / rhs;
    }
}

impl<T: Coords> Sum for CD<T> {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        iter.fold(Self::zero(), |acc, x| acc + x)
    }
}

impl<'a, T: Coords> Sum<&'a CD<T>> for CD<T> {
    fn sum<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        iter.copied().sum()
    }
}

impl<T: Coords> Product for CD<T>
where
    CD<T>: Associative,
{
    fn product<I: Iterator<Item = Self>>(iter: I) -> Self {
        iter.fold(Self::one(), |acc, x| acc * x)
    }
}

impl<'a, T: Coords> Product<&'a CD<T>> for CD<T>
where
    CD<T>: Associative,
{
    fn product<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        iter.copied().product()
    }
}

macro_rules! scalar_ops {
    ($($s:ty),*) => {$(
        impl<T: Coords<Scalar = $s>> Mul<$s> for CD<T> {
            type Output = Self;

            fn mul(self, rhs: $s) -> Self {
                self.scale(rhs)
            }
        }

        impl<T: Coords<Scalar = $s>> Mul<CD<T>> for $s {
            type Output = CD<T>;

            fn mul(self, rhs: CD<T>) -> CD<T> {
                rhs.scale(self)
            }
        }

        impl<T: Coords<Scalar = $s>> MulAssign<$s> for CD<T> {
            fn mul_assign(&mut self, rhs: $s) {
                *self = self.scale(rhs);
            }
        }
    )*};
}

macro_rules! field_ops {
    ($($s:ty),*) => {$(
        impl<T: Coords<Scalar = $s>> Div<$s> for CD<T> {
            type Output = Self;

            fn div(self, rhs: $s) -> Self {
                self.scale(1.0 / rhs)
            }
        }

        impl<T: Coords<Scalar = $s>> DivAssign<$s> for CD<T> {
            fn div_assign(&mut self, rhs: $s) {
                *self = *self / rhs;
            }
        }
    )*};
}

scalar_ops!(i8, i16, i32, i64, i128, isize, f32, f64);
field_ops!(f32, f64);
