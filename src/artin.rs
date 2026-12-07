use core::fmt;
use core::marker::PhantomData;
use core::ops::{Add, Mul, Neg, Sub};

use crate::algebra::{Algebra, Alternative, Associative, Composition, PowerAssociative};

type Brand<'id> = PhantomData<fn(&'id ()) -> &'id ()>;

pub struct Span<'id, A> {
    value: A,
    brand: Brand<'id>,
}

pub fn artin<A, R>(a: A, b: A, f: impl for<'id> FnOnce(Span<'id, A>, Span<'id, A>) -> R) -> R
where
    A: Alternative,
{
    f(Span::wrap(a), Span::wrap(b))
}

impl<'id, A> Span<'id, A> {
    fn wrap(value: A) -> Self {
        Span { value, brand: PhantomData }
    }

    pub fn get(self) -> A {
        self.value
    }
}

impl<A: Copy> Clone for Span<'_, A> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<A: Copy> Copy for Span<'_, A> {}

impl<A: PartialEq> PartialEq for Span<'_, A> {
    fn eq(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

impl<A: fmt::Debug> fmt::Debug for Span<'_, A> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Span").field(&self.value).finish()
    }
}

impl<'id, A: Alternative> Add for Span<'id, A> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Span::wrap(self.value + rhs.value)
    }
}

impl<'id, A: Alternative> Sub for Span<'id, A> {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        Span::wrap(self.value - rhs.value)
    }
}

impl<'id, A: Alternative> Neg for Span<'id, A> {
    type Output = Self;

    fn neg(self) -> Self {
        Span::wrap(-self.value)
    }
}

impl<'id, A: Alternative> Mul for Span<'id, A> {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Span::wrap(self.value * rhs.value)
    }
}

impl<'id, A: Alternative> Algebra for Span<'id, A> {
    type Scalar = A::Scalar;

    fn from_re(s: Self::Scalar) -> Self {
        Span::wrap(A::from_re(s))
    }

    fn re(&self) -> Self::Scalar {
        self.value.re()
    }

    fn conj(self) -> Self {
        Span::wrap(self.value.conj())
    }

    fn norm_sqr(self) -> Self::Scalar {
        self.value.norm_sqr()
    }

    fn scale(self, s: Self::Scalar) -> Self {
        Span::wrap(self.value.scale(s))
    }
}

impl<'id, A: Alternative> PowerAssociative for Span<'id, A> {}
impl<'id, A: Alternative> Alternative for Span<'id, A> {}
impl<'id, A: Alternative> Associative for Span<'id, A> {}
impl<'id, A: Alternative + Composition> Composition for Span<'id, A> {}
