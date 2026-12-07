use core::fmt;
use core::marker::PhantomData;
use core::ops::{Add, Mul, Neg, Sub};

use crate::algebra::{Algebra, Alternative, Associative, Composition, Euclidean, PowerAssociative};

type Brand<'id> = PhantomData<fn(&'id ()) -> &'id ()>;

/// A value inside an [`artin`] scope: built only from the scope's two generators,
/// so every product of `Span`s associates.
///
/// The `'id` brand is unique to each call of [`artin`], so values from two
/// different scopes cannot be mixed. Take the plain value back out with
/// [`get`](Span::get).
pub struct Span<'id, A> {
    value: A,
    brand: Brand<'id>,
}

/// Runs `f` with `a` and `b` wrapped as [`Span`]s that the type system treats as [`Associative`].
///
/// By [Artin's theorem](https://en.wikipedia.org/wiki/Alternative_algebra#Properties), the subalgebra an [`Alternative`] algebra generates
/// from any two elements is associative. So inside the scope, anything built
/// from `x` and `y` with `+`, `-`, `*`, conjugation, scaling and inverses
/// can be multiplied without choosing a grouping, and
/// [`product`](crate::Products::product) works on octonions.
///
/// ```
/// use octonion::prelude::*;
/// let a = Octonion::<i64>::from([1, 2, 0, 0, 3, 0, 0, 1]);
/// let b = Octonion::<i64>::from([0, 1, 0, -2, 0, 0, 1, 0]);
/// let w = artin(a, b, |x, y| [x, y, x, x * y].product().get());
/// assert_eq!(w, a * (b * (a * (a * b))));
/// ```
///
/// The brand keeps spans from escaping or mixing between scopes:
///
/// ```compile_fail
/// use octonion::*;
/// let a = Octonion::<i64>::basis(1);
/// artin(a, a, |x, _| artin(a, a, |y, _| x * y));
/// ```
pub fn artin<A, R>(a: A, b: A, f: impl for<'id> FnOnce(Span<'id, A>, Span<'id, A>) -> R) -> R
where
    A: Alternative,
{
    f(Span::wrap(a), Span::wrap(b))
}

impl<'id, A> Span<'id, A> {
    #[inline]
    const fn wrap(value: A) -> Self {
        Span { value, brand: PhantomData }
    }

    /// The plain value, leaving the scope.
    #[inline]
    #[must_use]
    pub fn get(self) -> A {
        self.value
    }
}

impl<A: Copy> Clone for Span<'_, A> {
    #[inline]
    fn clone(&self) -> Self {
        *self
    }
}

impl<A: Copy> Copy for Span<'_, A> {}

impl<A: PartialEq> PartialEq for Span<'_, A> {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

impl<A: fmt::Debug> fmt::Debug for Span<'_, A> {
    #[inline]
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("Span").field(&self.value).finish()
    }
}

impl<'id, A: Alternative> Add for Span<'id, A> {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self {
        Span::wrap(self.value + rhs.value)
    }
}

impl<'id, A: Alternative> Sub for Span<'id, A> {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Span::wrap(self.value - rhs.value)
    }
}

impl<'id, A: Alternative> Neg for Span<'id, A> {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        Span::wrap(-self.value)
    }
}

impl<'id, A: Alternative> Mul for Span<'id, A> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Span::wrap(self.value * rhs.value)
    }
}

impl<'id, A: Alternative> Algebra for Span<'id, A> {
    type Scalar = A::Scalar;

    #[inline]
    fn from_re(s: Self::Scalar) -> Self {
        Span::wrap(A::from_re(s))
    }

    #[inline]
    fn re(&self) -> Self::Scalar {
        self.value.re()
    }

    const ZERO: Self = Span::wrap(A::ZERO);
    const ONE: Self = Span::wrap(A::ONE);
    const SPLIT: bool = A::SPLIT;

    #[inline]
    fn conj(self) -> Self {
        Span::wrap(self.value.conj())
    }

    #[inline]
    fn im(self) -> Self {
        Span::wrap(self.value.im())
    }

    #[inline]
    fn sum_sq(self) -> Self::Scalar {
        self.value.sum_sq()
    }

    #[inline]
    fn norm_sqr(self) -> Self::Scalar {
        self.value.norm_sqr()
    }

    #[inline]
    fn scale(self, s: Self::Scalar) -> Self {
        Span::wrap(self.value.scale(s))
    }
}

impl<'id, A: Alternative> PowerAssociative for Span<'id, A> {}
impl<'id, A: Alternative> Alternative for Span<'id, A> {}
impl<'id, A: Alternative> Associative for Span<'id, A> {}
impl<'id, A: Alternative + Composition> Composition for Span<'id, A> {}
impl<'id, A: Alternative + Euclidean> Euclidean for Span<'id, A> {}
