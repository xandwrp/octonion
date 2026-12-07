#![cfg(any(feature = "std", feature = "libm"))]

use octonion::*;

type O = Octonion<f64>;
type O32 = Octonion<f32>;

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

fn near<A: Coords<Scalar = f64>>(a: A, b: A, tol: f64) -> bool {
    (0..A::DIM).all(|i| {
        let (x, y) = (a.coeff(i), b.coeff(i));
        x == y || (x - y).abs() <= tol * y.abs().max(1e-300)
    })
}

#[test]
fn norm_survives_huge_and_tiny() {
    let big = O::from([3e200, 4e200, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!(rel(big.norm(), 5e200) < 1e-15);
    let tiny = O::from([3e-170, 4e-170, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!(rel(tiny.norm(), 5e-170) < 1e-15);
    let sub = O::basis(3) * 5e-324;
    assert_eq!(sub.norm(), 5e-324);
    let top = O::from([f64::MAX, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert_eq!(top.norm(), f64::MAX);
    let f = O32::basis(2).scale(1e20);
    assert!(((f.norm() - 1e20) / 1e20).abs() < 1e-6);
    assert_eq!(O32::basis(5).scale(1e-25).norm(), 1e-25);
}

#[test]
fn norm_keeps_inf_and_nan() {
    assert_eq!(O::from_re(f64::INFINITY).norm(), f64::INFINITY);
    let neg = O::from_fn(|i| if i == 4 { f64::NEG_INFINITY } else { 0.0 });
    assert_eq!(neg.norm(), f64::INFINITY);
    assert!(O::from_re(f64::NAN).norm().is_nan());
    assert_eq!(O::zero().norm(), 0.0);
}

#[test]
fn inverse_and_division_across_the_range() {
    for s in [1e-320, 1e-200, 1e-160, 1e-25, 1.0, 1e25, 1e160, 1e200, 1e300] {
        let a = O::from([s, 2.0 * s, 0.0, -s, 0.0, 0.0, 0.5 * s, 0.0]);
        assert!(near(a / a, O::one(), 1e-15), "{s}: a / a = {:?}", a / a);
        let inv = a.inv().unwrap_or_else(|| panic!("{s}: no inverse"));
        if s > 1e-300 {
            assert!(near(inv * a, O::one(), 1e-14), "{s}: inv * a = {:?}", inv * a);
        }
        assert!(a.try_normalize().is_some(), "{s}");
        assert!((a.normalize().norm() - 1.0).abs() < 1e-15, "{s}");
    }
    let wide = O::from([1e-300, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]) / O::from_re(1e300);
    assert!(wide.is_zero() || wide.re() > 0.0);
    let back = O::from_re(1e300) / O::from_re(1e-5);
    assert!(rel(back.re(), 1e305) < 1e-15);
    let both_big = O::from([6e152, 0.0, 1e152, 0.0, 0.0, 0.0, 0.0, 0.0]) / O::from_re(2e291);
    assert!(rel(both_big.re(), 3e-139) < 1e-14, "{both_big:?}");
    let both_tiny = O::from([9e-152, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]) / O::from_re(1.8e-281);
    assert!(rel(both_tiny.re(), 5e129) < 1e-14, "{both_tiny:?}");
    let up = O::from_re(1e-300) / O::from_re(1e5);
    assert!(rel(up.re(), 1e-305) < 1e-15);
    assert!(rel(O::from_re(1e-200).inv().unwrap().re(), 1e200) < 1e-15);
    assert!(rel(O::from_re(1e200).inv().unwrap().re(), 1e-200) < 1e-15);
    let f = O32::basis(3).scale(1e-25);
    assert!(f.inv().is_some());
    assert!(f.try_normalize().is_some());
    assert!(near(O32::basis(2).scale(1e20).normalize().into_f64(), O::basis(2), 1e-6));
    assert_eq!(O::zero().inv(), None);
    assert_eq!(O::zero().try_normalize(), None);
}

trait IntoF64 {
    fn into_f64(self) -> O;
}

impl IntoF64 for O32 {
    fn into_f64(self) -> O {
        O::from_fn(|i| self.coeff(i) as f64)
    }
}

#[test]
fn imaginary_part_of_infinity_is_zero() {
    assert_eq!(O::from_re(f64::INFINITY).im(), O::zero());
    assert_eq!(O::from_re(f64::NEG_INFINITY).im(), O::zero());
    let a = O::from([f64::INFINITY, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert_eq!(a.im(), O::basis(1));
    assert_eq!(Quaternion::<f64>::from_re(f64::INFINITY).im(), Quaternion::zero());
    assert_eq!(f64::INFINITY.im(), 0.0);
}

#[test]
fn exp_and_ln_at_the_edges() {
    assert_eq!(O::from_re(709.8).exp(), O::from_re(f64::INFINITY));
    assert_eq!(O::from_re(f64::INFINITY).exp(), O::from_re(f64::INFINITY));
    assert_eq!(O::from_re(f64::NEG_INFINITY).exp(), O::zero());
    let a = O::from([f64::NEG_INFINITY, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]).exp();
    assert!(a.norm() == 0.0, "{a:?}");
    assert_eq!(O::from_re(f64::INFINITY).ln(), O::from_re(f64::INFINITY));
    let l = O::from([-1.0, 0.0, 1e-300, 0.0, 0.0, 0.0, 0.0, 0.0]).ln();
    assert!((l.coeff(2) - core::f64::consts::PI).abs() < 1e-15 && l.coeff(1) == 0.0, "{l:?}");
    let big = O::from([1e200, 1e200, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!(near(big.ln().exp(), big, 1e-12));
    let small = O::from([1e-200, 0.0, 0.0, -1e-200, 0.0, 0.0, 0.0, 0.0]);
    assert!(near(small.ln().exp(), small, 1e-12));
}

#[test]
fn zero_to_a_power_follows_the_reals() {
    assert_eq!(O::zero().powf(2.0), O::zero());
    assert_eq!(O::zero().powf(0.0), O::one());
    assert_eq!(O::zero().powf(-1.0), O::from_re(f64::INFINITY));
    assert!(O::zero().powf(f64::NAN).re().is_nan());
    assert_eq!(O::from_re(1e-320).powf(2.0), O::zero());
    assert_eq!(O::from_re(4.0).powf(0.0), O::one());
}

#[test]
fn integer_pow_does_not_overflow_past_the_answer() {
    assert_eq!(Octonion::<i64>::from_re(2).pow(32), Octonion::from_re(1i64 << 32));
    assert_eq!(Octonion::<i32>::from_re(3).pow(16), Octonion::from_re(43046721i32));
    assert_eq!(Octonion::<i8>::from_re(2).pow(6), Octonion::from_re(64i8));
    assert_eq!(Octonion::<i64>::from_re(-1).pow(u32::MAX), Octonion::from_re(-1i64));
}

#[test]
fn display_handles_integer_min() {
    let a = Octonion::<i8>::from([i8::MIN, 1, 0, 0, 0, 0, 0, 0]);
    assert_eq!(a.to_string(), "-128 + e₁");
    let b = Octonion::<i64>::from([1, i64::MIN, 0, 0, 0, 0, 0, -1]);
    assert_eq!(b.to_string(), "1 - 9223372036854775808e₁ - e₇");
    assert_eq!(format!("{:#}", b), "1 - 9223372036854775808*e1 - e7");
    let c = Quaternion::<i32>::from([0, -1, i32::MIN, 1]);
    assert_eq!(c.to_string(), "-e₁ - 2147483648e₂ + e₃");
}

#[test]
fn bad_split_message_never_underflows() {
    let e = BracketError::BadSplit { index: 0, split: 3, size: 0 };
    assert!(!e.to_string().is_empty());
}
