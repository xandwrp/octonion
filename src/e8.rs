//! The integral octonions: the Cayley integers, whose points form the [E8 lattice](https://en.wikipedia.org/wiki/E8_lattice).
//!
//! [`IntegralOctonion`] is an [`Octonion`] whose coordinates are all integers
//! or all halves of odd integers, in a pattern that keeps the set closed under
//! multiplication. It is a ring (not associative, but alternative), its norm is
//! always a whole number, and it has 240 units, the roots of E8.
//!
//! Which half-integer patterns are allowed depends on the multiplication table.
//! Write a point as `x = v / 2` with `v` an integer vector. Then `x` is integral
//! exactly when the set of coordinates where `v` is odd is one of the 16 words
//! of a Hamming code: empty, all eight, or one of 14 four-element blocks. Of
//! the 30 such codes on eight coordinates, 7 give a set closed under this
//! crate's multiplication, and they are the 7 maximal orders.
//!
//! All 7 are here, as [`Integral<O>`] with `O` one of [`Order1`] to
//! [`Order7`]. The more obvious code, each Fano line plus the real unit
//! (Kirmse's), is not closed; swapping the real unit with `eₖ` in it gives
//! `Orderk`. They are isomorphic rings, but they are different sets of
//! points, so the type keeps them apart, and [`Integral::to_order`] moves a
//! point between them when it lies in both.
//!
//! [`IntegralOctonion`] is [`Integral<Order1>`], the default. Its blocks
//! through the real unit are
//!
//! ```text
//! {0 1 2 3} {0 1 4 5} {0 3 4 6} {0 2 5 6} {0 2 4 7} {0 3 5 7} {0 1 6 7}
//! ```
//!
//! together with their complements. Its first block makes the Hurwitz
//! quaternions `½(±1 ± i ± j ± k)` integral, so the quaternion half of an
//! integral octonion is a Hurwitz quaternion. `Order2` and `Order3` share
//! that property; `Order4` to `Order7` do not.
//!
//! ```
//! use octonion::e8::IntegralOctonion;
//! use octonion::prelude::*;
//!
//! assert_eq!(IntegralOctonion::units().count(), 240);
//! let q = IntegralOctonion::nearest(octonion(0.4, 0.6, 0.45, 0.55, 0.1, 0.0, -0.1, 0.0)).unwrap();
//! assert_eq!(q.to_string(), "½(1 + e₁ + e₂ + e₃)");
//! let h = IntegralOctonion::from_doubled(octonion(1, 1, 1, 1, 0, 0, 0, 0)).unwrap();
//! assert!(h.is_unit());
//! assert_eq!(h.to_string(), "½(1 + e₁ + e₂ + e₃)");
//! assert!(IntegralOctonion::from_doubled(octonion(1, 1, 1, 0, 1, 0, 0, 0)).is_none());
//!
//! use octonion::e8::{Integral, Order5};
//! let g = Integral::<Order5>::from_doubled(octonion(1, 0, 0, 1, 0, 1, 1, 0)).unwrap();
//! assert!(g.is_unit());
//! assert_eq!(g.to_order::<octonion::e8::Order1>(), None);
//! ```

use core::fmt;
use core::hash::Hash;
use core::iter::Sum;
use core::marker::PhantomData;
use core::ops::{Add, AddAssign, Mul, MulAssign, Neg, Sub, SubAssign};

use crate::algebra::{Algebra, Coords};
use crate::{Octonion, octonion};

const LINES: [[u32; 3]; 7] = [[1, 2, 3], [1, 4, 5], [1, 7, 6], [2, 4, 6], [2, 5, 7], [3, 4, 7], [3, 6, 5]];

const fn code(k: u32) -> [u8; 16] {
    let mut c = [0u8; 16];
    c[1] = 0xFF;
    let mut n = 0;
    while n < 7 {
        let [a, b, d] = LINES[n];
        let m = 1 | 1 << a | 1 << b | 1 << d;
        let m = (m & !(1 | 1 << k)) | (m >> k & 1) | (m & 1) << k;
        c[2 + n] = m;
        c[9 + n] = !m;
        n += 1;
    }
    c
}

mod sealed {
    pub trait Sealed {}
}

/// One of the 7 maximal orders of the octonions: which half-integer points
/// count as integral. See the [module docs](self).
///
/// Sealed: [`Order1`] to [`Order7`] are the only ones, because no other
/// choice is closed under multiplication.
pub trait Order: sealed::Sealed + Copy + Eq + Hash + Default + fmt::Debug + 'static {
    /// The `k` in `Orderk`: this order is Kirmse's code with the real unit
    /// and `eₖ` swapped.
    const K: u32;

    /// The 16 code words as bit masks, bit `i` for coordinate `i`: a point
    /// `v / 2` is in this order exactly when the coordinates where `v` is odd
    /// form one of these. The first two are `0x00` and `0xFF`, then the 14
    /// four-element blocks.
    const CODE: [u8; 16];
}

macro_rules! orders {
    ($($name:ident = $k:literal),*) => {$(
        #[doc = concat!("The maximal order made by swapping the real unit with `e", stringify!($k), "` in Kirmse's code.")]
        #[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
        pub struct $name;

        impl sealed::Sealed for $name {}

        impl Order for $name {
            const K: u32 = $k;
            const CODE: [u8; 16] = code($k);
        }
    )*};
}

orders!(Order1 = 1, Order2 = 2, Order3 = 3, Order4 = 4, Order5 = 5, Order6 = 6, Order7 = 7);

/// The integral octonions of the default order, [`Order1`]. See the [module docs](self).
pub type IntegralOctonion = Integral<Order1>;

/// A point of the E8 lattice as an octonion: a Cayley integer in the order `O`.
/// See the [module docs](self); [`IntegralOctonion`] is the default order.
///
/// Stored as twice its value, an [`Octonion<i64>`], so every operation is
/// exact. Sums, differences, products and conjugates of integral octonions are
/// integral again; [`from_doubled`](Self::from_doubled) and
/// [`nearest`](Self::nearest) are the ways in.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct Integral<O: Order> {
    doubled: Octonion<i64>,
    order: PhantomData<O>,
}

impl<O: Order> Integral<O> {
    /// Zero.
    pub const ZERO: Self = Self::raw(Octonion::<i64>::ZERO);
    /// One.
    pub const ONE: Self = Self::raw(octonion(2, 0, 0, 0, 0, 0, 0, 0));
    /// The unit `e₁`.
    pub const E1: Self = Self::raw(octonion(0, 2, 0, 0, 0, 0, 0, 0));
    /// The unit `e₂`.
    pub const E2: Self = Self::raw(octonion(0, 0, 2, 0, 0, 0, 0, 0));
    /// The unit `e₃`.
    pub const E3: Self = Self::raw(octonion(0, 0, 0, 2, 0, 0, 0, 0));
    /// The unit `e₄`.
    pub const E4: Self = Self::raw(octonion(0, 0, 0, 0, 2, 0, 0, 0));
    /// The unit `e₅`.
    pub const E5: Self = Self::raw(octonion(0, 0, 0, 0, 0, 2, 0, 0));
    /// The unit `e₆`.
    pub const E6: Self = Self::raw(octonion(0, 0, 0, 0, 0, 0, 2, 0));
    /// The unit `e₇`.
    pub const E7: Self = Self::raw(octonion(0, 0, 0, 0, 0, 0, 0, 2));

    const fn raw(doubled: Octonion<i64>) -> Self {
        Integral { doubled, order: PhantomData }
    }

    fn in_code(v: Octonion<i64>) -> bool {
        let odd = (0..8).fold(0u8, |m, i| m | (((v[i] & 1) as u8) << i));
        O::CODE.contains(&odd)
    }

    /// The integral octonion `v / 2`, or `None` if that is not a lattice point.
    ///
    /// ```
    /// use octonion::e8::IntegralOctonion;
    /// use octonion::prelude::*;
    /// let h = IntegralOctonion::from_doubled(octonion(1, -1, 0, 0, 1, 1, 0, 0)).unwrap();
    /// assert_eq!(h.doubled(), octonion(1, -1, 0, 0, 1, 1, 0, 0));
    /// assert!(IntegralOctonion::from_doubled(octonion(1, 0, 0, 0, 0, 0, 0, 0)).is_none());
    /// ```
    #[must_use]
    pub fn from_doubled(v: Octonion<i64>) -> Option<Self> {
        Self::in_code(v).then_some(Self::raw(v))
    }

    /// The same point in the order `P`, or `None` if it is not integral there.
    /// Points with whole-number coordinates are in every order.
    ///
    /// ```
    /// use octonion::e8::{IntegralOctonion, Order2, Order4};
    /// use octonion::prelude::*;
    /// let h = IntegralOctonion::from_doubled(octonion(1, 1, 1, 1, 0, 0, 0, 0)).unwrap();
    /// assert!(h.to_order::<Order2>().is_some());
    /// assert!(h.to_order::<Order4>().is_none());
    /// ```
    #[must_use]
    pub fn to_order<P: Order>(self) -> Option<Integral<P>> {
        Integral::<P>::from_doubled(self.doubled)
    }

    /// Twice the value, as integers.
    #[must_use]
    pub const fn doubled(self) -> Octonion<i64> {
        self.doubled
    }

    /// The value, if every coordinate is a whole number.
    #[must_use]
    pub fn to_integer(self) -> Option<Octonion<i64>> {
        self.is_integer().then(|| halve(self.doubled))
    }

    /// Whether every coordinate is a whole number, rather than all halves.
    #[must_use]
    pub fn is_integer(self) -> bool {
        (0..8).all(|i| self.doubled[i] % 2 == 0)
    }

    /// The conjugate, which is integral too.
    #[must_use]
    pub fn conj(self) -> Self {
        Self::raw(self.doubled.conj())
    }

    /// The norm `x * x.conj()`, always a whole number.
    ///
    /// ```
    /// use octonion::e8::IntegralOctonion;
    /// use octonion::prelude::*;
    /// let h = IntegralOctonion::from_doubled(octonion(1, 1, 1, 1, 1, 1, 1, 1)).unwrap();
    /// assert_eq!(h.norm(), 2);
    /// ```
    #[must_use]
    pub fn norm(self) -> i64 {
        self.doubled.norm_sqr() / 4
    }

    /// Whether this is one of the 240 units, the elements of norm 1.
    #[must_use]
    pub fn is_unit(self) -> bool {
        self.norm() == 1
    }

    /// The inverse, which is integral only for units.
    #[must_use]
    pub fn inv(self) -> Option<Self> {
        self.is_unit().then(|| self.conj())
    }

    /// All 240 units: `±1`, `±e₁` ... `±e₇`, and the 224 of the form
    /// `½(±eₐ ± e_b ± e_c ± e_d)` over the 14 blocks of the code.
    ///
    /// ```
    /// use octonion::e8::IntegralOctonion;
    /// assert!(IntegralOctonion::units().all(|u| u.is_unit()));
    /// ```
    pub fn units() -> impl Iterator<Item = Self> + Clone {
        (0..240).map(|n| {
            if n < 16 {
                let v = Octonion::<i64>::basis(n / 2).scale(if n % 2 == 0 { 2 } else { -2 });
                return Self::raw(v);
            }
            let m = n - 16;
            let (block, signs) = (O::CODE[2 + m / 16], m % 16);
            let mut v = Octonion::<i64>::ZERO;
            let mut k = 0;
            for i in 0..8 {
                if block >> i & 1 == 1 {
                    v[i] = if signs >> k & 1 == 1 { -1 } else { 1 };
                    k += 1;
                }
            }
            Self::raw(v)
        })
    }

    /// The lattice point nearest to `x`, or `None` if a coordinate is not
    /// finite or too large for `i64`. Ties go to the first point found.
    ///
    /// This is the E8 quantizer: every point of space is within distance
    /// `1/√2` of the lattice.
    ///
    /// ```
    /// use octonion::e8::IntegralOctonion;
    /// use octonion::prelude::*;
    /// let x = octonion(0.4, 0.6, 0.45, 0.55, 0.1, 0.0, -0.1, 0.0);
    /// let q = IntegralOctonion::nearest(x).unwrap();
    /// assert_eq!(q.doubled(), octonion(1, 1, 1, 1, 0, 0, 0, 0));
    /// ```
    #[must_use]
    pub fn nearest(x: Octonion<f64>) -> Option<Self> {
        let limit = i64::MAX as f64 / 2.0;
        if !(0..8).all(|i| 2.0 * x[i] > -limit && 2.0 * x[i] < limit) {
            return None;
        }
        let mut best = None;
        let mut best_d = f64::INFINITY;
        for word in O::CODE {
            let mut v = Octonion::<i64>::ZERO;
            let mut d = 0.0;
            for i in 0..8 {
                let t = 2.0 * x[i];
                let c = f64::from(word >> i & 1);
                let z = c + 2.0 * round_half((t - c) / 2.0);
                d += (t - z) * (t - z);
                v[i] = z as i64;
            }
            if d < best_d {
                best_d = d;
                best = Some(Self::raw(v));
            }
        }
        best
    }

    /// Division with remainder: `(q, r)` with `self == q * rhs + r` and
    /// `r.norm() < rhs.norm()`, or `None` when `rhs` is zero.
    ///
    /// `q` is the lattice point nearest to `self / rhs`, found exactly in
    /// integer arithmetic, and `r.norm()` is at most half of `rhs.norm()`. This
    /// is what makes the Cayley integers a Euclidean ring.
    ///
    /// ```
    /// use octonion::e8::IntegralOctonion;
    /// use octonion::prelude::*;
    /// let a = IntegralOctonion::from(octonion(7, -3, 2, 0, 5, 1, 0, 4));
    /// let b = IntegralOctonion::from_doubled(octonion(3, 1, 1, 1, 1, -1, 1, 1)).unwrap();
    /// let (q, r) = a.div_rem(b).unwrap();
    /// assert_eq!(q * b + r, a);
    /// assert!(2 * r.norm() <= b.norm());
    /// ```
    #[must_use]
    pub fn div_rem(self, rhs: Self) -> Option<(Self, Self)> {
        let den = i128::from(rhs.doubled.norm_sqr());
        if den == 0 {
            return None;
        }
        let u = Octonion::<i128>::from_fn(|i| i128::from(self.doubled[i]));
        let w = Octonion::<i128>::from_fn(|i| i128::from(rhs.doubled[i]));
        let p = u * w.conj();
        let mut best = Octonion::<i64>::ZERO;
        let mut best_d = i128::MAX;
        for word in O::CODE {
            let mut v = Octonion::<i64>::ZERO;
            let mut d = 0i128;
            for i in 0..8 {
                let num = 2 * p[i];
                let c = i128::from(word >> i & 1);
                let z = nearest_with_parity(num, den, c);
                let e = num - den * z;
                d += e * e;
                v[i] = z as i64;
            }
            if d < best_d {
                best_d = d;
                best = v;
            }
        }
        let q = Self::raw(best);
        Some((q, self - q * rhs))
    }
}

fn halve(v: Octonion<i64>) -> Octonion<i64> {
    Octonion::from_fn(|i| v[i] / 2)
}

fn round_half(x: f64) -> f64 {
    let f = x - x % 1.0;
    let r = x - f;
    if r >= 0.5 {
        f + 1.0
    } else if r < -0.5 {
        f - 1.0
    } else {
        f
    }
}

fn nearest_with_parity(num: i128, den: i128, c: i128) -> i128 {
    let z0 = c + 2 * (num - c * den).div_euclid(2 * den);
    let z1 = z0 + 2;
    if (num - den * z0).abs() <= (num - den * z1).abs() { z0 } else { z1 }
}

impl<O: Order> Default for Integral<O> {
    /// One, matching [`Octonion`]'s default.
    fn default() -> Self {
        Self::ONE
    }
}

impl<O: Order> From<Octonion<i64>> for Integral<O> {
    fn from(x: Octonion<i64>) -> Self {
        Self::raw(x.scale(2))
    }
}

impl<O: Order> From<Integral<O>> for Octonion<f64> {
    fn from(x: Integral<O>) -> Self {
        Octonion::from_fn(|i| x.doubled[i] as f64 / 2.0)
    }
}

impl<O: Order> From<Integral<O>> for Octonion<f32> {
    fn from(x: Integral<O>) -> Self {
        Octonion::from_fn(|i| x.doubled[i] as f32 / 2.0)
    }
}

impl<O: Order> Add for Integral<O> {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self::raw(self.doubled + rhs.doubled)
    }
}

impl<O: Order> Sub for Integral<O> {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        Self::raw(self.doubled - rhs.doubled)
    }
}

impl<O: Order> Neg for Integral<O> {
    type Output = Self;

    fn neg(self) -> Self {
        Self::raw(-self.doubled)
    }
}

impl<O: Order> Mul for Integral<O> {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self::raw(halve(self.doubled * rhs.doubled))
    }
}

impl<O: Order> Mul<i64> for Integral<O> {
    type Output = Self;

    fn mul(self, rhs: i64) -> Self {
        Self::raw(self.doubled * rhs)
    }
}

impl<O: Order> Mul<Integral<O>> for i64 {
    type Output = Integral<O>;

    fn mul(self, rhs: Integral<O>) -> Integral<O> {
        rhs * self
    }
}

impl<O: Order> AddAssign for Integral<O> {
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl<O: Order> SubAssign for Integral<O> {
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl<O: Order> MulAssign for Integral<O> {
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl<O: Order> Sum for Integral<O> {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        iter.fold(Self::ZERO, Add::add)
    }
}

impl<O: Order> fmt::Display for Integral<O> {
    /// Whole-number points print like an [`Octonion`]; the others as `½(...)`
    /// around their doubled coordinates.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.to_integer() {
            Some(x) => fmt::Display::fmt(&x, f),
            None => {
                f.write_str("½(")?;
                fmt::Display::fmt(&self.doubled, f)?;
                f.write_str(")")
            }
        }
    }
}

impl<O: Order> fmt::Debug for Integral<O> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if O::K == 1 {
            f.write_str("IntegralOctonion")?;
        } else {
            write!(f, "Integral<Order{}>", O::K)?;
        }
        let mut list = f.debug_list();
        for i in 0..8 {
            list.entry(&Half(self.doubled[i]));
        }
        list.finish()
    }
}

struct Half(i64);

impl fmt::Debug for Half {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.0 % 2 == 0 {
            write!(f, "{}", self.0 / 2)
        } else {
            let sign = if self.0 < 0 { "-" } else { "" };
            write!(f, "{sign}{}.5", self.0.unsigned_abs() / 2)
        }
    }
}
