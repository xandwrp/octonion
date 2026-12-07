#![cfg(any(feature = "std", feature = "libm"))]

use octonion::*;

fn close<A: Coords<Scalar = f64>>(a: A, b: A) -> bool {
    (0..A::DIM).all(|i| (a.coeff(i) - b.coeff(i)).abs() < 1e-9)
}

fn sample() -> [Octonion<f64>; 3] {
    [
        Octonion::from([1.0, 2.0, 0.0, -1.0, 3.0, 0.5, 0.0, 1.0]),
        Octonion::from([0.0, 1.0, -2.0, 0.0, 1.0, 0.0, 4.0, -1.0]),
        Octonion::from([-0.3, 0.1, 0.2, -0.7, 0.0, 0.9, -0.4, 0.05]),
    ]
}

#[test]
fn norm_and_normalize() {
    let a: Octonion<f64> = Octonion::from([3.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0]);
    assert_eq!(a.norm(), 5.0);
    assert!((a.normalize().norm() - 1.0).abs() < 1e-15);
    assert_eq!(Octonion::<f64>::zero().try_normalize(), None);
}

#[test]
fn exp_of_pi_unit_is_minus_one() {
    for n in 1..8 {
        let e = Octonion::<f64>::basis(n);
        assert!(close((e * core::f64::consts::PI).exp(), -Octonion::one()));
    }
}

#[test]
fn exp_and_ln_invert_each_other() {
    for a in sample() {
        assert!(close(a.ln().exp(), a));
        assert!(close(a.im().exp().ln(), a.im()) || a.im().norm() > core::f64::consts::PI);
    }
    let neg = Octonion::<f64>::from_re(-2.0);
    assert!(close(neg.ln().exp(), neg));
    let s: Sedenion<f64> = Sedenion::from_fn(|i| (i as f64 - 7.0) / 10.0);
    assert!(close(s.ln().exp(), s));
}

#[test]
fn exp_of_imaginary_is_unit() {
    for a in sample() {
        assert!((a.im().exp().norm() - 1.0).abs() < 1e-12);
    }
}

#[test]
fn pow_matches_repeated_products() {
    let a = sample()[0];
    let mut want = Octonion::one();
    for n in 0..10 {
        assert!(close(a.pow(n), want));
        want *= a;
    }
    assert!(close(a.powi(-3).unwrap() * a.pow(3), Octonion::one()));
    assert!(close(a.powf(3.0), a.pow(3)));
    assert!(close(a.powf(0.5).pow(2), a));
    let i = Octonion::<i64>::basis(4);
    assert_eq!(i.pow(2), -Octonion::one());
    assert_eq!(i.pow(4), Octonion::one());
}

#[test]
fn seven_dimensional_cross_product() {
    let [a, b, _] = sample();
    let (a, b) = (a.im(), b.im());
    let c = a.cross(b);
    assert!(c.dot(a).abs() < 1e-12);
    assert!(c.dot(b).abs() < 1e-12);
    assert!(close(b.cross(a), -c));
    let lagrange = a.norm_sqr() * b.norm_sqr() - a.dot(b) * a.dot(b);
    assert!((c.norm_sqr() - lagrange).abs() < 1e-9);
    let x = Quaternion::<i64>::basis(1);
    let y = Quaternion::<i64>::basis(2);
    assert_eq!(x.cross(y), Quaternion::basis(3));
}

#[test]
fn dot_is_the_euclidean_one() {
    let [a, b, _] = sample();
    let want: f64 = (0..8).map(|i| a.coeff(i) * b.coeff(i)).sum();
    assert_eq!(a.dot(b), want);
    assert!(((a * b.conj()).re() - want).abs() < 1e-12);
}

#[test]
fn powi_of_a_zero_divisor_is_none() {
    assert_eq!(Octonion::<f64>::zero().powi(-2), None);
    assert_eq!(SplitComplex::<f64>::from([1.0, 1.0]).powi(-1), None);
    assert_eq!(SplitComplex::<f64>::from([1.0, 1.0]).powi(0), Some(SplitComplex::one()));
}

#[test]
fn ln_on_plain_scalars() {
    assert!((Algebra::ln(core::f64::consts::E) - 1.0).abs() < 1e-15);
    assert!((Algebra::ln(4.0f32) - 4.0f32.ln()).abs() < 1e-6);
    assert!((Algebra::exp(Algebra::ln(5.0f64)) - 5.0).abs() < 1e-14);
    assert!(Algebra::ln(-1.0f64).is_nan());
}

#[test]
fn f32_exp_ln_round_trip() {
    let a = Quaternion::<f32>::from([0.5, -1.0, 0.25, 2.0]);
    let back = a.ln().exp();
    for i in 0..4 {
        assert!((back.coeff(i) - a.coeff(i)).abs() < 1e-5);
    }
}
