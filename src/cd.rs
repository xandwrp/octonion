use core::fmt::{self, Write as _};
use core::ops::{Add, Mul, Neg, Sub};

use crate::algebra::{Algebra, Coords};
use crate::level::{CayleyDickson, Level};
use crate::scalar::Scalar;

#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
/// One Cayley–Dickson doubling: a pair `(a, b)` of the algebra below, standing for `a + b·ℓ`
/// with a new unit `ℓ` that squares to `-1`.
///
/// Multiplication is `(a, b)(c, d) = (ac - d̄b, da + bc̄)`. You will usually
/// use it through the aliases [`Complex`](crate::Complex),
/// [`Quaternion`](crate::Quaternion), [`Octonion`](crate::Octonion) and
/// [`Sedenion`](crate::Sedenion) rather than by name.
///
/// `#[repr(C)]`, so `Octonion<f32>` has exactly the layout of `[f32; 8]`, in
/// the coordinate order of [`Coords`].
#[repr(C)]
pub struct CD<T>(pub T, pub T);

pub(crate) fn name(dim: usize) -> Option<&'static str> {
    match dim {
        2 => Some("Complex"),
        4 => Some("Quaternion"),
        8 => Some("Octonion"),
        16 => Some("Sedenion"),
        _ => None,
    }
}

impl<T: Coords> fmt::Debug for CD<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match name(Self::DIM) {
            Some(n) => f.write_str(n)?,
            None => write!(f, "CD{}", Self::DIM)?,
        }
        let mut list = f.debug_list();
        for i in 0..Self::DIM {
            list.entry(&self.coeff(i));
        }
        list.finish()
    }
}

impl<T: Coords> Algebra for CD<T> {
    type Scalar = T::Scalar;

    fn from_re(s: Self::Scalar) -> Self {
        CD(T::from_re(s), T::zero())
    }

    fn re(&self) -> Self::Scalar {
        self.0.re()
    }

    fn conj(self) -> Self {
        CD(self.0.conj(), -self.1)
    }

    fn im(self) -> Self {
        CD(self.0.im(), self.1)
    }

    fn norm_sqr(self) -> Self::Scalar {
        self.0.norm_sqr() + self.1.norm_sqr()
    }

    fn scale(self, s: Self::Scalar) -> Self {
        CD(self.0.scale(s), self.1.scale(s))
    }
}

impl<T: Coords> Coords for CD<T> {
    const DIM: usize = 2 * T::DIM;

    fn from_fn(mut f: impl FnMut(usize) -> Self::Scalar) -> Self {
        let a = T::from_fn(&mut f);
        let b = T::from_fn(|i| f(i + T::DIM));
        CD(a, b)
    }

    fn coeff(&self, i: usize) -> Self::Scalar {
        assert!(
            i < Self::DIM,
            "coefficient index {i} is out of range: this algebra has indices 0 to {}",
            Self::DIM - 1
        );
        if i < T::DIM {
            self.0.coeff(i)
        } else {
            self.1.coeff(i - T::DIM)
        }
    }
}

impl<T: CayleyDickson> CayleyDickson for CD<T> {
    type Level = <T::Level as Level>::Next;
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

macro_rules! arrays {
    ($($n:literal => $ty:ty),* $(,)?) => {$(
        impl<T: Scalar + Coords<Scalar = T>> From<[T; $n]> for $ty {
            fn from(v: [T; $n]) -> Self {
                Self::from_fn(|i| v[i])
            }
        }

        impl<T: Scalar + Coords<Scalar = T>> From<$ty> for [T; $n] {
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

impl<T: Coords> fmt::Display for CD<T>
where
    T::Scalar: fmt::Display + PartialOrd,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let zero = T::Scalar::ZERO;
        let mut first = true;
        for i in 0..Self::DIM {
            let c = self.coeff(i);
            if c == zero {
                continue;
            }
            let neg = c < zero;
            match (first, neg) {
                (true, true) => f.write_str("-")?,
                (true, false) => {}
                (false, true) => f.write_str(" - ")?,
                (false, false) => f.write_str(" + ")?,
            }
            first = false;
            if i == 0 || (c != T::Scalar::ONE && c != -T::Scalar::ONE) {
                let mut out = Unsigned { f: &mut *f, skip: neg };
                match out.f.precision() {
                    Some(p) => write!(out, "{c:.p$}")?,
                    None => write!(out, "{c}")?,
                }
                if i > 0 && f.alternate() {
                    f.write_str("*")?;
                }
            }
            if i > 0 {
                unit(f, i)?;
            }
        }
        if first {
            match f.precision() {
                Some(p) => write!(f, "{zero:.p$}")?,
                None => write!(f, "{zero}")?,
            }
        }
        Ok(())
    }
}

struct Unsigned<'a, 'b> {
    f: &'a mut fmt::Formatter<'b>,
    skip: bool,
}

impl fmt::Write for Unsigned<'_, '_> {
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
        self.f.write_str(s)
    }
}

fn unit(f: &mut fmt::Formatter<'_>, i: usize) -> fmt::Result {
    f.write_str("e")?;
    if f.alternate() {
        return write!(f, "{i}");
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
        let sub = char::from_u32(0x2080 + d as u32).unwrap_or('?');
        write!(f, "{sub}")?;
    }
    Ok(())
}
