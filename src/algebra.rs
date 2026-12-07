use core::fmt::Debug;
use core::ops::{Add, Mul, Neg, Sub};

use crate::scalar::{Field, OrderedField, Real, Scalar};

/// A unital algebra over a [`Scalar`]: values you can add, subtract, negate and multiply.
///
/// This is the base trait for every type in the crate. Which laws the
/// multiplication obeys is said by the marker traits [`Commutative`],
/// [`Associative`], [`Alternative`], [`PowerAssociative`], [`Composition`]
/// and [`Division`], and the methods that depend on a law ask for it.
///
/// Implementors supply [`from_re`](Algebra::from_re), [`re`](Algebra::re),
/// [`conj`](Algebra::conj), [`norm_sqr`](Algebra::norm_sqr) and
/// [`scale`](Algebra::scale); everything else is derived from those and the
/// operators.
pub trait Algebra:
    Copy
    + PartialEq
    + Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Neg<Output = Self>
    + Mul<Output = Self>
{
    /// The real number type each coordinate is made of.
    type Scalar: Scalar;

    /// Zero, the additive identity.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let a: Octonion<f64> = Octonion::ZERO;
    /// assert!(a.is_zero());
    /// ```
    const ZERO: Self;
    /// One, the multiplicative identity.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let q: Quaternion<f32> = Quaternion::ONE;
    /// assert_eq!(q * Quaternion::K, Quaternion::K);
    /// ```
    const ONE: Self;

    #[doc(hidden)]
    const SPLIT: bool = false;

    /// The element with real part `s` and every imaginary part zero.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// assert_eq!(Octonion::<i64>::from_re(5), Octonion::from([5, 0, 0, 0, 0, 0, 0, 0]));
    /// ```
    #[must_use]
    fn from_re(s: Self::Scalar) -> Self;
    /// The real part: the coefficient of `1`.
    #[must_use]
    fn re(&self) -> Self::Scalar;
    /// The conjugate: the real part kept, every imaginary part negated.
    ///
    /// `(a * b).conj() == b.conj() * a.conj()`, and `a * a.conj()` is the real
    /// number [`norm_sqr`](Algebra::norm_sqr).
    #[must_use]
    fn conj(self) -> Self;
    /// The norm form `a * a.conj()`, a real number.
    ///
    /// In a [`Euclidean`] algebra this is the squared length, the sum of the
    /// squares of every coordinate. In a split algebra the coordinates past
    /// each `Plus` doubling count negatively, so it can be zero or negative
    /// for a nonzero value. Exact for integer scalars, and needs no square root.
    #[must_use]
    fn norm_sqr(self) -> Self::Scalar;
    /// Multiplies every coordinate by `s`. For the built-in types `a * s` and `s * a` do the same.
    #[must_use]
    fn scale(self, s: Self::Scalar) -> Self;

    #[doc(hidden)]
    fn sum_sq(self) -> Self::Scalar {
        self.norm_sqr()
    }

    /// The additive identity.
    #[must_use]
    fn zero() -> Self {
        Self::ZERO
    }

    /// The multiplicative identity, `1`.
    #[must_use]
    fn one() -> Self {
        Self::ONE
    }

    /// The imaginary part: `self` with its real part set to zero.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let a = Quaternion::<i64>::from([7, 1, 2, 3]);
    /// assert_eq!(a.im(), Quaternion::from([0, 1, 2, 3]));
    /// ```
    #[must_use]
    fn im(self) -> Self {
        self - Self::from_re(self.re())
    }

    /// Whether every coordinate is zero.
    #[must_use]
    fn is_zero(&self) -> bool {
        *self == Self::zero()
    }

    /// `a * b - b * a`. Zero exactly when `a` and `b` commute.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let i = Quaternion::<i64>::basis(1);
    /// let j = Quaternion::<i64>::basis(2);
    /// assert_eq!(i.commutator(j), Quaternion::basis(3).scale(2));
    /// ```
    #[must_use]
    fn commutator(self, rhs: Self) -> Self {
        self * rhs - rhs * self
    }

    /// `(a * b) * c - a * (b * c)`. Zero exactly when this triple associates.
    ///
    /// Always zero for quaternions and below. For octonions it is zero whenever
    /// two of the three arguments are equal (alternativity), and usually nonzero
    /// otherwise.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let e = Octonion::<i64>::basis;
    /// assert!(!e(1).associator(e(2), e(4)).is_zero());
    /// assert!(e(1).associator(e(1), e(4)).is_zero());
    /// ```
    #[must_use]
    fn associator(self, b: Self, c: Self) -> Self {
        (self * b) * c - self * (b * c)
    }

    /// The two-sided inverse `conj(a) / norm_sqr(a)`, or `None` when the norm is zero.
    ///
    /// For every [`Composition`] algebra over a [`Field`]. In a [`Division`]
    /// algebra only zero has no inverse; in a split algebra the null values,
    /// whose norm is zero, have none either. In an octonion it cancels from
    /// either side: `a.inv() * (a * b) == b` and `(b * a) * a.inv() == b`.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let a = Octonion::<f64>::from([1.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]);
    /// assert_eq!(a.inv(), Some(a.conj() / 4.0));
    /// assert_eq!(a.inv().unwrap() * a, Octonion::one());
    /// assert_eq!(Octonion::<f64>::zero().inv(), None);
    /// ```
    #[must_use]
    fn inv(self) -> Option<Self>
    where
        Self: Composition,
        Self::Scalar: Field,
    {
        let (b, n, k) = rescaled(self);
        if n == Self::Scalar::ZERO {
            None
        } else {
            Some(b.conj().scale(Self::Scalar::ONE / n).scale(k))
        }
    }

    /// `self` multiplied by itself `n` times; `pow(0)` is `1`.
    ///
    /// Only for [`PowerAssociative`] algebras, where powers of one value do not
    /// depend on grouping, so this can square and multiply.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let e = Octonion::<i64>::basis(6);
    /// assert_eq!(e.pow(2), -Octonion::one());
    /// assert_eq!(e.pow(4), Octonion::one());
    /// ```
    #[must_use]
    fn pow(self, n: u32) -> Self
    where
        Self: PowerAssociative,
    {
        let mut base = self;
        let mut n = n;
        let mut acc = Self::one();
        while n > 0 {
            if n & 1 == 1 {
                acc = acc * base;
            }
            n >>= 1;
            if n > 0 {
                base = base * base;
            }
        }
        acc
    }

    /// An integer power that may be negative: `powi(-n)` is `inv().pow(n)`.
    ///
    /// `None` only when `n` is negative and `self` has no inverse.
    #[must_use]
    fn powi(self, n: i32) -> Option<Self>
    where
        Self: Composition + PowerAssociative,
        Self::Scalar: Field,
    {
        if n < 0 {
            Some(self.inv()?.pow(n.unsigned_abs()))
        } else {
            Some(self.pow(n as u32))
        }
    }

    /// The cross product of the imaginary parts: `Im(Im(a) * Im(b))`.
    ///
    /// On octonions this is the [7-dimensional cross product](https://en.wikipedia.org/wiki/Seven-dimensional_cross_product), on quaternions the
    /// familiar 3-dimensional one. The result is orthogonal to both inputs, flips
    /// sign when they swap, and its squared length is
    /// `|a|²|b|² - (a·b)²` for imaginary `a` and `b`.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let a = Octonion::<i64>::from([0, 1, 2, 0, 0, 0, 0, 0]);
    /// let b = Octonion::<i64>::from([0, 0, 0, 0, 1, 0, 0, 1]);
    /// let c = a.cross(b);
    /// assert_eq!((c.dot(a), c.dot(b)), (0, 0));
    /// assert_eq!(b.cross(a), -c);
    /// ```
    #[must_use]
    fn cross(self, rhs: Self) -> Self
    where
        Self: Composition,
    {
        (self.im() * rhs.im()).im()
    }

    /// The Euclidean length, `sqrt(norm_sqr)`.
    ///
    /// Needs the `std` or `libm` feature. In a [`Composition`] algebra
    /// `(a * b).norm() == a.norm() * b.norm()`. Like `f64::hypot`, it is
    /// accurate across the whole range of the scalar even where `norm_sqr`
    /// itself would overflow or underflow.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// # #[cfg(any(feature = "std", feature = "libm"))] {
    /// let a = Octonion::<f64>::from([3e200, 4e200, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    /// assert_eq!(a.norm_sqr(), f64::INFINITY);
    /// assert!((a.norm() / 5e200 - 1.0).abs() < 1e-15);
    /// # }
    /// ```
    #[must_use]
    fn norm(self) -> Self::Scalar
    where
        Self: Euclidean,
        Self::Scalar: Real,
    {
        let (_, n, k) = rescaled(self);
        Real::sqrt(n) / k
    }

    /// `self` scaled to length 1. Zero comes back as NaN, like `0.0 / 0.0`;
    /// use [`try_normalize`](Algebra::try_normalize) to catch it.
    #[must_use]
    fn normalize(self) -> Self
    where
        Self: Euclidean,
        Self::Scalar: Real,
    {
        let (b, n, _) = rescaled(self);
        b.scale(Self::Scalar::ONE / Real::sqrt(n))
    }

    /// `self` scaled to length 1, or `None` for zero.
    #[must_use]
    fn try_normalize(self) -> Option<Self>
    where
        Self: Euclidean,
        Self::Scalar: Real,
    {
        let (b, n, _) = rescaled(self);
        if n == Self::Scalar::ZERO {
            None
        } else {
            Some(b.scale(Self::Scalar::ONE / Real::sqrt(n)))
        }
    }

    /// The exponential, `e^a = e^re (cos|v| + v/|v| sin|v|)` where `v` is the imaginary part.
    ///
    /// Any single value generates a copy of the complex numbers, so this is the
    /// complex exponential along the direction of `v`, and it is defined for every
    /// [`PowerAssociative`] algebra here, sedenions included.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// # #[cfg(any(feature = "std", feature = "libm"))] {
    /// use core::f64::consts::PI;
    /// let e5 = Octonion::<f64>::basis(5);
    /// assert!(((e5 * PI).exp() + Octonion::one()).norm() < 1e-15);
    /// # }
    /// ```
    #[must_use]
    fn exp(self) -> Self
    where
        Self: Euclidean + PowerAssociative,
        Self::Scalar: Real,
    {
        let v = self.im();
        let t = v.norm();
        let e = Real::exp(self.re());
        if t == Self::Scalar::ZERO {
            return Self::from_re(e);
        }
        Self::from_re(e * Real::cos(t)) + v.scale(e * (Real::sin(t) / t))
    }

    /// The principal logarithm, the inverse of [`exp`](Algebra::exp) with the
    /// imaginary part's length in `[0, π]`.
    ///
    /// A negative real number has no preferred imaginary direction, so its
    /// logarithm points along `e1`: `ln(-1) = π e1`.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// # #[cfg(any(feature = "std", feature = "libm"))] {
    /// let a = Octonion::<f64>::from([1.0, -2.0, 0.5, 0.0, 3.0, 0.0, 1.0, 0.0]);
    /// assert!((a.ln().exp() - a).norm() < 1e-12);
    /// # }
    /// ```
    #[must_use]
    fn ln(self) -> Self
    where
        Self: Coords + Euclidean + PowerAssociative,
        Self::Scalar: Real,
    {
        let re = self.re();
        let v = self.im();
        let t = v.norm();
        if t == Self::Scalar::ZERO && Self::DIM == 1 {
            return Self::from_re(Real::ln(re));
        }
        let r = Self::from_re(Real::ln(self.norm()));
        let theta = Real::atan2(t, re);
        if t == Self::Scalar::ZERO {
            r + Self::basis(1).scale(theta)
        } else {
            r + v.scale(theta / t)
        }
    }

    /// A real power, `exp(s * ln(a))`.
    ///
    /// Zero follows `f64::powf`: `0^s` is `0` for positive `s`, `1` for
    /// `s == 0`, infinity for negative `s`, and NaN for NaN.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// # #[cfg(any(feature = "std", feature = "libm"))] {
    /// let a = Octonion::<f64>::from([1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0]);
    /// assert!((a.powf(0.5).pow(2) - a).norm() < 1e-12);
    /// # }
    /// ```
    #[must_use]
    fn powf(self, s: Self::Scalar) -> Self
    where
        Self: Coords + Euclidean + PowerAssociative,
        Self::Scalar: Real,
    {
        if self.is_zero() {
            let zero = Self::Scalar::ZERO;
            return Self::from_re(if s > zero {
                zero
            } else if s == zero {
                Self::Scalar::ONE
            } else if s < zero {
                Self::Scalar::ONE / zero
            } else {
                s
            });
        }
        if s == Self::Scalar::ZERO {
            return Self::one();
        }
        self.ln().scale(s).exp()
    }
}

pub(crate) fn rescaled<A: Algebra>(a: A) -> (A, A::Scalar, A::Scalar)
where
    A::Scalar: Field,
{
    let size = a.sum_sq();
    match <A::Scalar as Field>::rescale(size) {
        None if A::SPLIT => (a, a.norm_sqr(), A::Scalar::ONE),
        None => (a, size, A::Scalar::ONE),
        Some(k) => {
            let b = a.scale(k);
            (b, b.norm_sqr(), k)
        }
    }
}

/// An [`Algebra`] with a fixed number of real coordinates, one per basis unit.
///
/// Coordinate `0` is the real part and coordinate `n` is the coefficient of
/// `e_n`. For octonions that is the order of `[T; 8]`, which
/// `From` converts to and from.
pub trait Coords: Algebra {
    /// How many coordinates: 1, 2, 4, 8, 16, ...
    const DIM: usize;

    /// Builds a value from its coordinates, calling `f(0)` to `f(DIM - 1)` in order.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let a = Octonion::<i64>::from_fn(|i| i as i64);
    /// assert_eq!(a, Octonion::from([0, 1, 2, 3, 4, 5, 6, 7]));
    /// ```
    #[must_use]
    fn from_fn(f: impl FnMut(usize) -> Self::Scalar) -> Self;
    /// A reference to coordinate `i`. Panics if `i >= DIM`. `a[i]` does the same.
    #[must_use]
    fn coeff_ref(&self, i: usize) -> &Self::Scalar;
    /// A mutable reference to coordinate `i`, to change one coordinate in
    /// place. Panics if `i >= DIM`. `a[i] = x` does the same.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let mut q = Quaternion::<f64>::ONE;
    /// q[2] = 5.0;
    /// *q.coeff_mut(3) += 1.0;
    /// assert_eq!(q, quaternion(1.0, 0.0, 5.0, 1.0));
    /// assert_eq!(q[2], 5.0);
    /// ```
    fn coeff_mut(&mut self, i: usize) -> &mut Self::Scalar;
    /// Coordinate `i`. Panics if `i >= DIM`.
    #[must_use]
    #[inline]
    fn coeff(&self, i: usize) -> Self::Scalar {
        *self.coeff_ref(i)
    }

    /// The Euclidean inner product: the sum of the products of matching coordinates.
    ///
    /// Exact for integer scalars, and in a [`Euclidean`] algebra equal to
    /// `(a * b.conj()).re()`.
    #[must_use]
    fn dot(self, rhs: Self) -> Self::Scalar {
        let mut acc = Self::Scalar::ZERO;
        for i in 0..Self::DIM {
            acc = acc + self.coeff(i) * rhs.coeff(i);
        }
        acc
    }

    /// The basis unit `e_n`: `1` when `n` is 0, otherwise an imaginary unit that squares to `-1`.
    /// Panics if `n >= DIM`.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let e = Octonion::<i64>::basis;
    /// assert_eq!(e(1) * e(2), e(3));
    /// assert_eq!(e(2) * e(1), -e(3));
    /// ```
    #[must_use]
    fn basis(n: usize) -> Self {
        assert!(
            n < Self::DIM,
            "basis index {n} is out of range: this algebra has units 0 to {}",
            Self::DIM - 1
        );
        Self::from_fn(|i| if i == n { Self::Scalar::ONE } else { Self::Scalar::ZERO })
    }
}

/// Powers of a single value do not depend on grouping: `(a * a) * a == a * (a * a)`.
///
/// True for every Cayley–Dickson algebra, sedenions included. Unlocks
/// [`pow`](Algebra::pow), [`exp`](Algebra::exp) and [`ln`](Algebra::ln).
#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be power-associative",
    label = "powers of a single value may depend on grouping here",
    note = "implement `PowerAssociative` only if `(a * a) * a == a * (a * a)` for every `a`"
)]
pub trait PowerAssociative: Algebra {}

/// Any product built from two values ignores grouping.
///
/// True up to octonions. In particular `(a * a) * b == a * (a * b)` and
/// `(a * b) * b == a * (b * b)`. Sedenions lose it.
#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be alternative",
    label = "`(a * a) * b` and `a * (a * b)` may differ here",
    note = "implement `Alternative` only if any product of two values gives the same result however it is grouped"
)]
pub trait Alternative: PowerAssociative {}

/// Every product ignores grouping: `(a * b) * c == a * (b * c)`.
///
/// True up to quaternions, and inside an [`artin`](crate::artin) scope. Unlocks
/// [`Products::product`](crate::Products::product) and `Iterator::product`.
#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be associative",
    label = "`(a * b) * c` and `a * (b * c)` may differ here",
    note = "pick a grouping explicitly with `product_with(Bracketing::Left)` or a `Tree`"
)]
pub trait Associative: Alternative {}

/// Order does not matter: `a * b == b * a`. True for reals and complex numbers only.
#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to be commutative",
    label = "`a * b` and `b * a` may differ here",
    note = "`commutator(a, b)` measures the difference"
)]
pub trait Commutative: Algebra {}

/// The norm multiplies: `(a * b).norm_sqr() == a.norm_sqr() * b.norm_sqr()`.
///
/// True up to octonions, split versions included. Unlocks
/// [`cross`](Algebra::cross), and with a [`Field`] scalar
/// [`inv`](Algebra::inv). In a [`Euclidean`] algebra over an [`OrderedField`]
/// it also means nonzero values never multiply to zero, which is
/// [`Division`]; split algebras keep the law but have zero divisors.
#[diagnostic::on_unimplemented(
    message = "`{Self}` is not known to preserve the norm",
    label = "`|a * b|` may differ from `|a| * |b|` here, and nonzero values may multiply to zero",
    note = "implement `Composition` only if `(a * b).norm_sqr() == a.norm_sqr() * b.norm_sqr()` for every `a` and `b`"
)]
pub trait Composition: Algebra {}

/// The norm is the sum of the squares of the coordinates, so over an
/// [`OrderedField`] only zero has norm zero.
///
/// True for the scalars and every doubling with [`Minus`](crate::Minus).
/// Split algebras, built with [`Plus`](crate::Plus), have an indefinite norm
/// and do not get it. Unlocks [`norm`](Algebra::norm),
/// [`normalize`](Algebra::normalize), [`exp`](Algebra::exp),
/// [`ln`](Algebra::ln) and [`powf`](Algebra::powf), which all assume a
/// positive length.
#[diagnostic::on_unimplemented(
    message = "`{Self}` does not have a Euclidean norm",
    label = "this needs `norm_sqr` to be a sum of squares, positive for every nonzero value",
    note = "split algebras, built with `Plus`, have an indefinite norm: nonzero values can have norm zero or below, so lengths, `exp` and `ln` are not defined the Euclidean way"
)]
pub trait Euclidean: Algebra {}

/// Every nonzero value has an inverse: a [`Euclidean`] [`Composition`]
/// algebra over an [`OrderedField`].
///
/// Real, complex, quaternion and octonion over `f32`, `f64` or an exact
/// ordered field. Split algebras, and fields like the complex numbers where a
/// sum of squares can vanish, do not qualify. Implemented automatically.
/// Unlocks the `/` operator between two values.
#[diagnostic::on_unimplemented(
    message = "`{Self}` is not a division algebra: some nonzero values have no inverse",
    label = "`/` needs every nonzero value to be invertible",
    note = "division algebras are real, complex, quaternion and octonion with Euclidean norm, over `f32`, `f64` or another `OrderedField`",
    note = "`a.inv()` still works on any composition algebra over a field, returning `None` for values without an inverse"
)]
pub trait Division: Composition<Scalar: OrderedField> + Euclidean {}

impl<A: Composition<Scalar: OrderedField> + Euclidean> Division for A {}
