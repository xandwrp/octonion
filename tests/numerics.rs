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
fn imaginary_part_of_infinity_is_zero() {
    assert_eq!(O::from_re(f64::INFINITY).im(), O::zero());
    assert_eq!(O::from_re(f64::NEG_INFINITY).im(), O::zero());
    let a = O::from([f64::INFINITY, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert_eq!(a.im(), O::basis(1));
    assert_eq!(Quaternion::<f64>::from_re(f64::INFINITY).im(), Quaternion::zero());
    assert_eq!(f64::INFINITY.im(), 0.0);
}
