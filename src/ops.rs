use core::iter::{Product, Sum};
use core::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

use crate::algebra::{Algebra, Associative, Coords, Division, rescaled};
use crate::cd::{CD, Sign};

impl<T: Coords, S: Sign> AddAssign for CD<T, S> {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl<T: Coords, S: Sign> SubAssign for CD<T, S> {
    #[inline]
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl<T: Coords, S: Sign> MulAssign for CD<T, S> {
    #[inline]
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl<T: Coords, S: Sign> Div for CD<T, S>
where
    Self: Division,
{
    type Output = Self;

    #[inline]
    fn div(self, rhs: Self) -> Self {
        let (a, _, ka) = rescaled(self);
        let (b, n, kb) = rescaled(rhs);
        let one = <Self as Algebra>::Scalar::ONE;
        let q = (a * b.conj()).scale(one / n);
        if ka == kb { q } else { q.scale(kb).scale(one / ka) }
    }
}

impl<T: Coords, S: Sign> DivAssign for CD<T, S>
where
    Self: Division,
{
    #[inline]
    fn div_assign(&mut self, rhs: Self) {
        *self = *self / rhs;
    }
}

impl<T: Coords, S: Sign> Sum for CD<T, S> {
    #[inline]
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        iter.fold(Self::zero(), |acc, x| acc + x)
    }
}

impl<'a, T: Coords, S: Sign> Sum<&'a CD<T, S>> for CD<T, S> {
    #[inline]
    fn sum<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        iter.copied().sum()
    }
}

impl<T: Coords, S: Sign> Product for CD<T, S>
where
    Self: Associative,
{
    #[inline]
    fn product<I: Iterator<Item = Self>>(iter: I) -> Self {
        iter.fold(Self::one(), |acc, x| acc * x)
    }
}

impl<'a, T: Coords, S: Sign> Product<&'a CD<T, S>> for CD<T, S>
where
    Self: Associative,
{
    #[inline]
    fn product<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        iter.copied().product()
    }
}

macro_rules! by_ref {
    ($($tr:ident $m:ident $(where $b:ident)?),*) => {$(
        impl<T: Coords, S: Sign> $tr<&CD<T, S>> for CD<T, S>
        $(where CD<T, S>: $b)?
        {
            type Output = Self;

            #[inline]
            fn $m(self, rhs: &Self) -> Self {
                $tr::$m(self, *rhs)
            }
        }

        impl<T: Coords, S: Sign> $tr<CD<T, S>> for &CD<T, S>
        $(where CD<T, S>: $b)?
        {
            type Output = CD<T, S>;

            #[inline]
            fn $m(self, rhs: CD<T, S>) -> CD<T, S> {
                $tr::$m(*self, rhs)
            }
        }

        impl<T: Coords, S: Sign> $tr<&CD<T, S>> for &CD<T, S>
        $(where CD<T, S>: $b)?
        {
            type Output = CD<T, S>;

            #[inline]
            fn $m(self, rhs: &CD<T, S>) -> CD<T, S> {
                $tr::$m(*self, *rhs)
            }
        }
    )*};
}

by_ref!(Add add, Sub sub, Mul mul, Div div where Division);

impl<T: Coords, S: Sign> Neg for &CD<T, S> {
    type Output = CD<T, S>;

    #[inline]
    fn neg(self) -> CD<T, S> {
        -*self
    }
}

macro_rules! scalar_ops {
    ($($s:ty),*) => {$(
        impl<T: Coords<Scalar = $s>, S: Sign> From<$s> for CD<T, S> {
            #[inline]
            fn from(s: $s) -> Self {
                Self::from_re(s)
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Mul<$s> for CD<T, S> {
            type Output = Self;

            #[inline]
            fn mul(self, rhs: $s) -> Self {
                self.scale(rhs)
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Mul<$s> for &CD<T, S> {
            type Output = CD<T, S>;

            #[inline]
            fn mul(self, rhs: $s) -> CD<T, S> {
                self.scale(rhs)
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Mul<CD<T, S>> for $s {
            type Output = CD<T, S>;

            #[inline]
            fn mul(self, rhs: CD<T, S>) -> CD<T, S> {
                rhs.scale(self)
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Mul<&CD<T, S>> for $s {
            type Output = CD<T, S>;

            #[inline]
            fn mul(self, rhs: &CD<T, S>) -> CD<T, S> {
                rhs.scale(self)
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> MulAssign<$s> for CD<T, S> {
            #[inline]
            fn mul_assign(&mut self, rhs: $s) {
                *self = self.scale(rhs);
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Add<$s> for CD<T, S> {
            type Output = Self;

            #[inline]
            fn add(self, rhs: $s) -> Self {
                self + Self::from_re(rhs)
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Add<CD<T, S>> for $s {
            type Output = CD<T, S>;

            #[inline]
            fn add(self, rhs: CD<T, S>) -> CD<T, S> {
                <CD<T, S> as Algebra>::from_re(self) + rhs
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Sub<$s> for CD<T, S> {
            type Output = Self;

            #[inline]
            fn sub(self, rhs: $s) -> Self {
                self - Self::from_re(rhs)
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Sub<CD<T, S>> for $s {
            type Output = CD<T, S>;

            #[inline]
            fn sub(self, rhs: CD<T, S>) -> CD<T, S> {
                <CD<T, S> as Algebra>::from_re(self) - rhs
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> AddAssign<$s> for CD<T, S> {
            #[inline]
            fn add_assign(&mut self, rhs: $s) {
                *self = *self + rhs;
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> SubAssign<$s> for CD<T, S> {
            #[inline]
            fn sub_assign(&mut self, rhs: $s) {
                *self = *self - rhs;
            }
        }
    )*};
}

macro_rules! field_ops {
    ($($s:ty),*) => {$(
        impl<T: Coords<Scalar = $s>, S: Sign> Div<$s> for CD<T, S> {
            type Output = Self;

            #[inline]
            fn div(self, rhs: $s) -> Self {
                self.scale(1.0 / rhs)
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Div<$s> for &CD<T, S> {
            type Output = CD<T, S>;

            #[inline]
            fn div(self, rhs: $s) -> CD<T, S> {
                *self / rhs
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> Div<CD<T, S>> for $s
        where
            CD<T, S>: Division,
        {
            type Output = CD<T, S>;

            #[inline]
            fn div(self, rhs: CD<T, S>) -> CD<T, S> {
                CD::from_halves(T::from_re(self), T::zero()) / rhs
            }
        }

        impl<T: Coords<Scalar = $s>, S: Sign> DivAssign<$s> for CD<T, S> {
            #[inline]
            fn div_assign(&mut self, rhs: $s) {
                *self = *self / rhs;
            }
        }
    )*};
}

scalar_ops!(i8, i16, i32, i64, i128, isize, f32, f64);
field_ops!(f32, f64);
