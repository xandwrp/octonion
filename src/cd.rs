use core::fmt::{self, Write as _};
use core::hash::Hash;
use core::marker::PhantomData;
use core::ops::{Add, Index, IndexMut, Mul, Neg, Sub};

use crate::algebra::{Algebra, Coords, Euclidean};
use crate::level::{CayleyDickson, Level};
use crate::scalar::Scalar;
use crate::{Complex, Octonion, Quaternion};

mod sealed {
    pub trait Sealed {}
    pub trait Layer: super::Sign {}
}

/// What the new unit `ℓ` of a doubling squares to: [`Minus`] for `-1`, [`Plus`] for `+1`.
///
/// Sealed: these two are the only signs.
pub trait Sign: sealed::Sealed + Copy + Default + Eq + Hash + fmt::Debug + 'static {
    /// `true` when `ℓ² = +1`, a split doubling.
    const SPLIT: bool;
}

/// `ℓ² = -1`: the ordinary doubling, and the default. Doubling with `Minus` all
/// the way up gives the complex numbers, quaternions, octonions and sedenions,
/// whose norm is the sum of the squares of the coordinates.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Minus;

/// `ℓ² = +1`: the split doubling. The norm becomes indefinite, so nonzero
/// values can have norm zero and multiply to zero, but every law the level
/// keeps still holds: split-octonions are alternative and their norm
/// multiplies. See [`SplitOctonion`](crate::SplitOctonion).
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Plus;

/// The sign of the first doubling, the one directly over the scalars: `Base<Minus>` for
/// the complex numbers and the algebras above them, `Base<Plus>` for the split-complex numbers.
///
/// It is a separate type from the plain sign so that the aliases never coincide:
/// `Quaternion<T>` can only be read with `T` a scalar, which is what lets
/// `Quaternion::new(1.0, 2.0, 3.0, 4.0)` infer `f64` with no turbofish.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Base<S>(PhantomData<S>);

impl sealed::Sealed for Minus {}
impl sealed::Sealed for Plus {}
impl<S: sealed::Layer> sealed::Sealed for Base<S> {}
impl sealed::Layer for Minus {}
impl sealed::Layer for Plus {}

impl<S: sealed::Layer> Sign for Base<S> {
    const SPLIT: bool = S::SPLIT;
}

impl Sign for Minus {
    const SPLIT: bool = false;
}

impl Sign for Plus {
    const SPLIT: bool = true;
}

/// One [Cayley–Dickson](https://en.wikipedia.org/wiki/Cayley%E2%80%93Dickson_construction) doubling: a pair `(a, b)` of the algebra below, standing for `a + b·ℓ`
/// with a new unit `ℓ` whose square is set by the [`Sign`] `S`: `-1` by default, `+1` for
/// a split algebra.
///
/// Multiplication is `(a, b)(c, d) = (ac + ℓ² d̄b, da + bc̄)`. You will usually
/// use it through the aliases [`Complex`](crate::Complex),
/// [`Quaternion`](crate::Quaternion), [`Octonion`](crate::Octonion),
/// [`Sedenion`](crate::Sedenion) and their split versions rather than by name.
///
/// `#[repr(C)]`, so `Octonion<f32>` has exactly the layout of `[f32; 8]`, in
/// the coordinate order of [`Coords`]. With the `bytemuck` feature it is
/// `Pod`, so `bytemuck::cast_slice` turns `&[Octonion<f32>]` into `&[f32]`
/// and back without copying. Build one from halves with [`CD::from_halves`], and
/// read the halves as `x.0` and `x.1`, or match them with `let CD { 0: a, 1: b, .. } = x`.
///
/// `Default` is the multiplicative identity `1`, not zero, so a
/// `#[derive(Default)]` struct holding a rotation quaternion starts as the
/// identity rotation. Use [`Algebra::zero`] for zero.
///
/// ```
/// use octonion::prelude::*;
/// assert_eq!(Quaternion::<f32>::default(), Quaternion::one());
/// ```
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
#[repr(C)]
pub struct CD<T, S = Minus>(pub T, pub T, PhantomData<S>);

impl<T, S> CD<T, S> {
    /// The pair `(a, b)`, standing for `a + b·ℓ`, from the two halves one
    /// level down. For coordinates, use the `new` of the concrete type, like
    /// [`Quaternion::new`](crate::Quaternion).
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let q = Quaternion::from_halves(complex(1, 2), complex(3, 4));
    /// assert_eq!(q, quaternion(1, 2, 3, 4));
    /// let j = SplitComplex::<i64>::from_halves(0, 1);
    /// assert_eq!(j * j, SplitComplex::<i64>::ONE);
    /// ```
    #[must_use]
    pub const fn from_halves(a: T, b: T) -> Self {
        CD(a, b, PhantomData)
    }
}

impl<T: Scalar + Coords<Scalar = T>, A: sealed::Layer> CD<T, Base<A>> {
    /// The imaginary unit `i`, or `j` with `j² = +1` for split-complex numbers.
    pub const I: Self = CD::from_halves(T::ZERO, T::ONE);

    /// `re + im·i`.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// const Z: Complex<f64> = Complex::new(3.0, 4.0);
    /// assert_eq!(Z.norm_sqr(), 25.0);
    /// type C = Complex<i64>;
    /// assert_eq!(C::I * C::I, -C::ONE);
    /// ```
    #[must_use]
    pub const fn new(re: T, im: T) -> Self {
        CD::from_halves(re, im)
    }

    /// The coordinates `[re, im]`.
    #[must_use]
    pub fn to_array(self) -> [T; 2] {
        self.into()
    }
}

impl<T: Scalar + Coords<Scalar = T>, A: sealed::Layer, B: sealed::Layer> CD<CD<T, Base<A>>, B> {
    /// `i`, the unit `e₁`.
    pub const I: Self = CD::from_halves(CD::<T, Base<A>>::I, <CD<T, Base<A>> as Algebra>::ZERO);
    /// `j`, the unit `e₂`.
    pub const J: Self = CD::from_halves(<CD<T, Base<A>> as Algebra>::ZERO, <CD<T, Base<A>> as Algebra>::ONE);
    /// `k`, the unit `e₃`, with `i * j == k`.
    pub const K: Self = CD::from_halves(<CD<T, Base<A>> as Algebra>::ZERO, CD::<T, Base<A>>::I);

    /// `w + x·i + y·j + z·k`.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// const Q: Quaternion<f64> = Quaternion::new(1.0, 2.0, 3.0, 4.0);
    /// assert_eq!(Q.to_array(), [1.0, 2.0, 3.0, 4.0]);
    /// type Q64 = Quaternion<i64>;
    /// assert_eq!(Q64::I * Q64::J, Q64::K);
    /// assert_eq!(Q64::J * Q64::I, -Q64::K);
    /// ```
    #[must_use]
    pub const fn new(w: T, x: T, y: T, z: T) -> Self {
        CD::from_halves(CD::from_halves(w, x), CD::from_halves(y, z))
    }

    /// The coordinates `[w, x, y, z]`.
    #[must_use]
    pub fn to_array(self) -> [T; 4] {
        self.into()
    }
}

impl<T: Scalar + Coords<Scalar = T>, A: sealed::Layer, B: sealed::Layer, C: sealed::Layer> CD<CD<CD<T, Base<A>>, B>, C> {
    /// The unit `e₁`.
    pub const E1: Self = CD::from_halves(CD::<CD<T, Base<A>>, B>::I, <CD<CD<T, Base<A>>, B> as Algebra>::ZERO);
    /// The unit `e₂`.
    pub const E2: Self = CD::from_halves(CD::<CD<T, Base<A>>, B>::J, <CD<CD<T, Base<A>>, B> as Algebra>::ZERO);
    /// The unit `e₃`.
    pub const E3: Self = CD::from_halves(CD::<CD<T, Base<A>>, B>::K, <CD<CD<T, Base<A>>, B> as Algebra>::ZERO);
    /// The unit `e₄`, the one the last doubling adds.
    pub const E4: Self = CD::from_halves(<CD<CD<T, Base<A>>, B> as Algebra>::ZERO, <CD<CD<T, Base<A>>, B> as Algebra>::ONE);
    /// The unit `e₅`.
    pub const E5: Self = CD::from_halves(<CD<CD<T, Base<A>>, B> as Algebra>::ZERO, CD::<CD<T, Base<A>>, B>::I);
    /// The unit `e₆`.
    pub const E6: Self = CD::from_halves(<CD<CD<T, Base<A>>, B> as Algebra>::ZERO, CD::<CD<T, Base<A>>, B>::J);
    /// The unit `e₇`.
    pub const E7: Self = CD::from_halves(<CD<CD<T, Base<A>>, B> as Algebra>::ZERO, CD::<CD<T, Base<A>>, B>::K);

    /// `a0 + a1·e₁ + ... + a7·e₇`.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// type O = Octonion<i64>;
    /// const A: O = O::new(1, 2, 0, 0, 0, 0, 0, 3);
    /// assert_eq!(A, O::ONE + O::E1 * 2 + O::E7 * 3);
    /// assert_eq!(O::E1 * O::E2, O::E3);
    /// assert_eq!(O::E4 * O::E4, -O::ONE);
    /// ```
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub const fn new(a0: T, a1: T, a2: T, a3: T, a4: T, a5: T, a6: T, a7: T) -> Self {
        CD::from_halves(
            CD::from_halves(CD::from_halves(a0, a1), CD::from_halves(a2, a3)),
            CD::from_halves(CD::from_halves(a4, a5), CD::from_halves(a6, a7)),
        )
    }

    /// The coordinates `[a0, ..., a7]`.
    #[must_use]
    pub fn to_array(self) -> [T; 8] {
        self.into()
    }
}

impl<T: Scalar + Coords<Scalar = T>, A: sealed::Layer, B: sealed::Layer, C: sealed::Layer, D: sealed::Layer>
    CD<CD<CD<CD<T, Base<A>>, B>, C>, D>
{

    /// The 16 coordinates.
    #[must_use]
    pub fn to_array(self) -> [T; 16] {
        self.into()
    }
}

impl<T: Coords, S: Sign> Default for CD<T, S> {
    #[inline]
    fn default() -> Self {
        Self::one()
    }
}

pub(crate) fn name(dim: usize, split: bool) -> Option<&'static str> {
    Some(match (dim, split) {
        (2, false) => "Complex",
        (4, false) => "Quaternion",
        (8, false) => "Octonion",
        (16, false) => "Sedenion",
        (2, true) => "SplitComplex",
        (4, true) => "SplitQuaternion",
        (8, true) => "SplitOctonion",
        _ => return None,
    })
}

impl<T: Coords, S: Sign> fmt::Debug for CD<T, S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match name(Self::DIM, Self::SPLIT) {
            Some(n) => f.write_str(n)?,
            None if Self::SPLIT => write!(f, "SplitCD{}", Self::DIM)?,
            None => write!(f, "CD{}", Self::DIM)?,
        }
        let mut list = f.debug_list();
        for i in 0..Self::DIM {
            list.entry(&self.coeff(i));
        }
        list.finish()
    }
}

impl<T: Coords, S: Sign> Algebra for CD<T, S> {
    type Scalar = T::Scalar;

    const ZERO: Self = CD::from_halves(T::ZERO, T::ZERO);
    const ONE: Self = CD::from_halves(T::ONE, T::ZERO);
    const SPLIT: bool = T::SPLIT || S::SPLIT;

    #[inline]
    fn from_re(s: Self::Scalar) -> Self {
        CD::from_halves(T::from_re(s), T::zero())
    }

    #[inline]
    fn re(&self) -> Self::Scalar {
        self.0.re()
    }

    #[inline]
    fn conj(self) -> Self {
        CD::from_halves(self.0.conj(), -self.1)
    }

    #[inline]
    fn im(self) -> Self {
        CD::from_halves(self.0.im(), self.1)
    }

    #[inline]
    fn norm_sqr(self) -> Self::Scalar {
        let (a, b) = (self.0.norm_sqr(), self.1.norm_sqr());
        if S::SPLIT { a - b } else { a + b }
    }

    #[inline]
    fn sum_sq(self) -> Self::Scalar {
        self.0.sum_sq() + self.1.sum_sq()
    }

    #[inline]
    fn scale(self, s: Self::Scalar) -> Self {
        CD::from_halves(self.0.scale(s), self.1.scale(s))
    }
}

impl<T: Coords + Euclidean> Euclidean for CD<T, Minus> {}
impl<T: Coords + Euclidean> Euclidean for CD<T, Base<Minus>> {}

impl<T: Coords, S: Sign> Coords for CD<T, S> {
    const DIM: usize = 2 * T::DIM;

    #[inline]
    fn from_fn(mut f: impl FnMut(usize) -> Self::Scalar) -> Self {
        let a = T::from_fn(&mut f);
        let b = T::from_fn(|i| f(i + T::DIM));
        CD::from_halves(a, b)
    }

    #[inline]
    fn coeff_ref(&self, i: usize) -> &Self::Scalar {
        check(i, Self::DIM);
        if i < T::DIM {
            self.0.coeff_ref(i)
        } else {
            self.1.coeff_ref(i - T::DIM)
        }
    }

    #[inline]
    fn coeff_mut(&mut self, i: usize) -> &mut Self::Scalar {
        check(i, Self::DIM);
        if i < T::DIM {
            self.0.coeff_mut(i)
        } else {
            self.1.coeff_mut(i - T::DIM)
        }
    }
}

#[inline]
#[track_caller]
fn check(i: usize, dim: usize) {
    assert!(i < dim, "coefficient index {i} is out of range: this algebra has indices 0 to {}", dim - 1);
}

impl<T: Coords, S: Sign> Index<usize> for CD<T, S> {
    type Output = T::Scalar;

    #[inline]
    fn index(&self, i: usize) -> &T::Scalar {
        self.coeff_ref(i)
    }
}

impl<T: Coords, S: Sign> IndexMut<usize> for CD<T, S> {
    #[inline]
    fn index_mut(&mut self, i: usize) -> &mut T::Scalar {
        self.coeff_mut(i)
    }
}

impl<T: CayleyDickson, S: Sign> CayleyDickson for CD<T, S> {
    type Level = <T::Level as Level>::Next;
}

impl<T: Algebra, S: Sign> Add for CD<T, S> {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self {
        CD::from_halves(self.0 + rhs.0, self.1 + rhs.1)
    }
}

impl<T: Algebra, S: Sign> Sub for CD<T, S> {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        CD::from_halves(self.0 - rhs.0, self.1 - rhs.1)
    }
}

impl<T: Algebra, S: Sign> Neg for CD<T, S> {
    type Output = Self;

    #[inline]
    fn neg(self) -> Self {
        CD::from_halves(-self.0, -self.1)
    }
}

impl<T: Algebra, S: Sign> Mul for CD<T, S> {
    type Output = Self;

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        let CD(a, b, _) = self;
        let CD(c, d, _) = rhs;
        let twist = d.conj() * b;
        let ac = a * c;
        CD::from_halves(if S::SPLIT { ac + twist } else { ac - twist }, d * a + b * c.conj())
    }
}

macro_rules! arrays {
    ($($n:literal => [$($s:ident),+] $ty:ty),* $(,)?) => {$(
        impl<T: Scalar + Coords<Scalar = T>, $($s: Sign),+> From<[T; $n]> for $ty {
            #[inline]
            fn from(v: [T; $n]) -> Self {
                Self::from_fn(|i| v[i])
            }
        }

        impl<T: Scalar + Coords<Scalar = T>, $($s: Sign),+> From<$ty> for [T; $n] {
            #[inline]
            fn from(x: $ty) -> Self {
                core::array::from_fn(|i| x.coeff(i))
            }
        }
    )*};
}

arrays! {
    2 => [A] CD<T, A>,
    4 => [A, B] CD<CD<T, A>, B>,
    8 => [A, B, C] CD<CD<CD<T, A>, B>, C>,
    16 => [A, B, C, D] CD<CD<CD<CD<T, A>, B>, C>, D>,
}

#[derive(Clone, Copy)]
struct Style {
    precision: Option<usize>,
    alternate: bool,
    plus: bool,
}

impl<T: Coords, S: Sign> fmt::Display for CD<T, S>
where
    T::Scalar: fmt::Display + PartialOrd,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let style = Style { precision: f.precision(), alternate: f.alternate(), plus: f.sign_plus() };
        let Some(width) = f.width() else {
            return terms(self, f, style);
        };
        let mut count = Count(0);
        terms(self, &mut count, style)?;
        let pad = width.saturating_sub(count.0);
        let (before, after) = match f.align() {
            Some(fmt::Alignment::Left) => (0, pad),
            Some(fmt::Alignment::Center) => (pad / 2, pad - pad / 2),
            _ => (pad, 0),
        };
        let fill = f.fill();
        for _ in 0..before {
            f.write_char(fill)?;
        }
        terms(self, f, style)?;
        for _ in 0..after {
            f.write_char(fill)?;
        }
        Ok(())
    }
}

fn terms<A, W>(x: &A, out: &mut W, style: Style) -> fmt::Result
where
    A: Coords,
    A::Scalar: fmt::Display + PartialOrd,
    W: fmt::Write,
{
    let zero = A::Scalar::ZERO;
    let mut first = true;
    for i in 0..A::DIM {
        let c = x.coeff(i);
        if c == zero {
            continue;
        }
        let mut buf = Buf::new();
        let text = match style.precision {
            Some(p) => write!(buf, "{c:.p$}"),
            None => write!(buf, "{c}"),
        }
        .ok()
        .map(|()| buf.text());
        let zeroish = match text {
            Some(t) => rounds_to_zero(t),
            None => {
                let mut z = Zeroish { zero: false, other: false };
                match style.precision {
                    Some(p) => write!(z, "{c:.p$}")?,
                    None => write!(z, "{c}")?,
                }
                z.zero && !z.other
            }
        };
        if zeroish {
            continue;
        }
        let neg = c < zero;
        match (first, neg) {
            (true, true) => out.write_str("-")?,
            (true, false) if style.plus => out.write_str("+")?,
            (true, false) => {}
            (false, true) => out.write_str(" - ")?,
            (false, false) => out.write_str(" + ")?,
        }
        first = false;
        let unit_only = i > 0
            && match text {
                Some(t) => is_one(t),
                None => c == A::Scalar::ONE || c == -A::Scalar::ONE,
            };
        if !unit_only {
            match text {
                Some(t) => out.write_str(t)?,
                None => {
                    let mut unsigned = Unsigned { out: &mut *out, skip: neg };
                    match style.precision {
                        Some(p) => write!(unsigned, "{c:.p$}")?,
                        None => write!(unsigned, "{c}")?,
                    }
                }
            }
            if i > 0 {
                if style.alternate {
                    out.write_str("*")?;
                } else if !text.is_none_or(is_plain) {
                    out.write_str("·")?;
                }
            }
        }
        if i > 0 {
            unit(out, i, style.alternate)?;
        }
    }
    if first {
        if style.plus {
            out.write_str("+")?;
        }
        match style.precision {
            Some(p) => write!(out, "{zero:.p$}")?,
            None => write!(out, "{zero}")?,
        }
    }
    Ok(())
}

fn rounds_to_zero(t: &str) -> bool {
    t.bytes().all(|b| b == b'0' || b == b'.') && t.contains('0')
}

fn is_one(t: &str) -> bool {
    t.strip_prefix('1').is_some_and(|r| r.is_empty() || (r.starts_with('.') && r[1..].bytes().all(|b| b == b'0')))
}

fn is_plain(t: &str) -> bool {
    t.bytes().all(|b| b.is_ascii_digit() || b == b'.')
}

struct Buf {
    bytes: [u8; 64],
    len: usize,
    signed: bool,
}

impl Buf {
    #[must_use]
    fn new() -> Self {
        Buf { bytes: [0; 64], len: 0, signed: false }
    }

    fn text(&self) -> &str {
        let start = usize::from(self.signed);
        core::str::from_utf8(&self.bytes[start..self.len]).unwrap_or("")
    }
}

impl fmt::Write for Buf {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        let end = self.len + s.len();
        if end > self.bytes.len() {
            return Err(fmt::Error);
        }
        if self.len == 0 && s.starts_with('-') {
            self.signed = true;
        }
        self.bytes[self.len..end].copy_from_slice(s.as_bytes());
        self.len = end;
        Ok(())
    }
}

struct Zeroish {
    zero: bool,
    other: bool,
}

impl fmt::Write for Zeroish {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        for b in s.bytes() {
            match b {
                b'0' => self.zero = true,
                b'.' | b'-' => {}
                _ => self.other = true,
            }
        }
        Ok(())
    }
}

struct Count(usize);

impl fmt::Write for Count {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        self.0 += s.chars().count();
        Ok(())
    }
}

struct Unsigned<'a, W> {
    out: &'a mut W,
    skip: bool,
}

impl<W: fmt::Write> fmt::Write for Unsigned<'_, W> {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        let s = match (self.skip, s.strip_prefix('-')) {
            (true, Some(rest)) => {
                self.skip = false;
                rest
            }
            _ => s,
        };
        if !s.is_empty() {
            self.skip = false;
        }
        self.out.write_str(s)
    }
}

fn unit<W: fmt::Write>(out: &mut W, i: usize, ascii: bool) -> fmt::Result {
    out.write_str("e")?;
    if ascii {
        return write!(out, "{i}");
    }
    let mut digits = [0u8; 20];
    let mut n = i;
    let mut len = 0;
    while n > 0 || len == 0 {
        digits[len] = (n % 10) as u8;
        n /= 10;
        len += 1;
    }
    for &d in digits[..len].iter().rev() {
        out.write_char(char::from_u32(0x2080 + d as u32).unwrap_or('?'))?;
    }
    Ok(())
}

/// `re + im·i`, with the scalar inferred.
///
/// ```
/// use octonion::prelude::*;
/// let z = complex(3.0, 4.0);
/// assert_eq!(z * z.conj(), Complex::from_re(25.0));
/// ```
#[must_use]
pub const fn complex<T: Scalar + Coords<Scalar = T>>(re: T, im: T) -> Complex<T> {
    CD::from_halves(re, im)
}

/// `w + x·i + y·j + z·k`, with the scalar inferred.
///
/// ```
/// use octonion::prelude::*;
/// let q = quaternion(0.0, 1.0, 0.0, 0.0) * quaternion(0.0, 0.0, 1.0, 0.0);
/// assert_eq!(q, quaternion(0.0, 0.0, 0.0, 1.0));
/// ```
#[must_use]
pub const fn quaternion<T: Scalar + Coords<Scalar = T>>(w: T, x: T, y: T, z: T) -> Quaternion<T> {
    Quaternion::<T>::new(w, x, y, z)
}

/// `a0 + a1·e₁ + ... + a7·e₇`, with the scalar inferred.
///
/// ```
/// use octonion::prelude::*;
/// let a = octonion(1, 2, 0, 0, 0, 0, 0, 3);
/// assert_eq!(a.to_array(), [1, 2, 0, 0, 0, 0, 0, 3]);
/// ```
#[must_use]
#[allow(clippy::too_many_arguments)]
pub const fn octonion<T: Scalar + Coords<Scalar = T>>(
    a0: T,
    a1: T,
    a2: T,
    a3: T,
    a4: T,
    a5: T,
    a6: T,
    a7: T,
) -> Octonion<T> {
    Octonion::<T>::new(a0, a1, a2, a3, a4, a5, a6, a7)
}
