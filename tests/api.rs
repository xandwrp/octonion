#![allow(clippy::op_ref)]

use octonion::*;

type O = Octonion<i64>;
type Q = Quaternion<f64>;

#[test]
fn constants_are_the_units() {
    const UNITS: [O; 8] = [O::ONE, O::E1, O::E2, O::E3, O::E4, O::E5, O::E6, O::E7];
    for (n, u) in UNITS.iter().enumerate() {
        assert_eq!(*u, O::basis(n));
    }
    assert_eq!(O::ZERO, O::zero());
    assert_eq!(Q::I * Q::J, Q::K);
    assert_eq!(Q::ONE, Q::one());
    assert_eq!(Complex::<f32>::I * Complex::<f32>::I, -Complex::<f32>::ONE);
    assert_eq!(Sedenion::<i32>::ONE, Sedenion::one());
    assert_eq!(SplitOctonion::<i64>::E5 * SplitOctonion::<i64>::E5, SplitOctonion::ONE);
}

#[test]
fn constructors_agree() {
    const A: O = O::new(1, 2, 3, 4, 5, 6, 7, 8);
    assert_eq!(A, O::from([1, 2, 3, 4, 5, 6, 7, 8]));
    assert_eq!(octonion(1, 2, 3, 4, 5, 6, 7, 8), A);
    assert_eq!(A.to_array(), [1, 2, 3, 4, 5, 6, 7, 8]);
    assert_eq!(quaternion(1.0, 2.0, 3.0, 4.0), Q::new(1.0, 2.0, 3.0, 4.0));
    assert_eq!(complex(1.5f32, -2.0).to_array(), [1.5, -2.0]);
    assert_eq!(Quaternion::new(1, 2, 3, 4).to_array(), [1, 2, 3, 4]);
    assert_eq!(Sedenion::<i64>::ONE.to_array()[0], 1);
    let q: Q = 2.5.into();
    assert_eq!(q, Q::from_re(2.5));
    assert_eq!(O::from(7), O::from_re(7));
}

#[test]
fn scalars_mix_in_from_either_side() {
    let q = quaternion(1.0, 2.0, 3.0, 4.0);
    assert_eq!(q + 1.0, quaternion(2.0, 2.0, 3.0, 4.0));
    assert_eq!(1.0 + q, q + 1.0);
    assert_eq!(q - 1.0, quaternion(0.0, 2.0, 3.0, 4.0));
    assert_eq!(1.0 - q, quaternion(0.0, -2.0, -3.0, -4.0));
    let mut r = q;
    r += 2.0;
    r -= 1.0;
    assert_eq!(r, q + 1.0);
    let half = quaternion(1.0, 1.0, 1.0, 1.0);
    assert_eq!(2.0 / half, quaternion(0.5, -0.5, -0.5, -0.5));
    assert_eq!(1.0 / half, half.inv().unwrap());
}

#[test]
fn references_work_like_values() {
    let a = octonion(1, 2, 0, -1, 0, 3, 0, 1);
    let b = octonion(0, 1, 1, 0, -2, 0, 1, 0);
    assert_eq!(&a * &b, a * b);
    assert_eq!(a * &b, a * b);
    assert_eq!(&a * b, a * b);
    assert_eq!(&a + &b, a + b);
    assert_eq!(&a - b, a - b);
    assert_eq!(-&a, -a);
    assert_eq!(&a * 3, a * 3);
    assert_eq!(3 * &a, a * 3);
    let (x, y) = (quaternion(1.0, 2.0, 0.0, 0.0), quaternion(0.0, 0.0, 1.0, 1.0));
    assert_eq!(&x / &y, x / y);
    assert_eq!(&x / 2.0, x / 2.0);
    fn generic_sum<A: Copy>(xs: &[A]) -> A
    where
        for<'a> &'a A: core::ops::Add<&'a A, Output = A>,
    {
        xs[1..].iter().fold(xs[0], |acc, x| &acc + x)
    }
    assert_eq!(generic_sum(&[a, b, a]), a + b + a);
}

#[test]
fn indexing_reads_and_writes_coordinates() {
    let mut a = O::ZERO;
    for i in 0..8 {
        a[i] = i as i64 * 10;
    }
    assert_eq!(a, octonion(0, 10, 20, 30, 40, 50, 60, 70));
    assert_eq!(a[5], 50);
    a[7] += 1;
    assert_eq!(*a.coeff_ref(7), 71);
    let mut s = Sedenion::<f32>::ONE;
    s[15] = 2.0;
    assert_eq!(s.coeff(15), 2.0);
}

#[test]
#[should_panic(expected = "coefficient index 8 is out of range")]
fn indexing_past_the_end_panics() {
    let _ = O::ONE[8];
}

#[test]
fn halves_destructure_from_outside() {
    let x = octonion(1, 2, 3, 4, 5, 6, 7, 8);
    assert_eq!((x.0, x.1), (quaternion(1, 2, 3, 4), quaternion(5, 6, 7, 8)));
    let CD { 0: a, 1: b, .. } = x;
    assert_eq!((a, b), (x.0, x.1));
}

#[test]
fn new_infers_the_scalar() {
    assert_eq!(Complex::new(1.5, 2.0), complex(1.5, 2.0));
    assert_eq!(Quaternion::new(1, 2, 3, 4), quaternion(1, 2, 3, 4));
    assert_eq!(Octonion::new(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0), octonion(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0));
    assert_eq!(SplitComplex::new(0, 1) * SplitComplex::new(0, 1), SplitComplex::ONE);
    assert_eq!(SplitQuaternion::new(1i8, 0, 0, 0), SplitQuaternion::ONE);
    let q: Quaternion<f32> = Quaternion::new(0.0, 1.0, 0.0, 0.0);
    assert_eq!(q * q, -Quaternion::ONE);
    let i: Complex<f64> = Complex::I;
    let qi: Quaternion<i64> = Quaternion::I;
    assert_eq!((i * i, qi * qi), (-Complex::ONE, -Quaternion::ONE));
}
