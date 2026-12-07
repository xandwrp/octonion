use octonion::*;

#[test]
fn scalar_multiplication_from_either_side() {
    let a = Octonion::from([1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, -3.0]);
    assert_eq!(a * 2.0, Octonion::from([2.0, 4.0, 0.0, 0.0, 0.0, 0.0, 0.0, -6.0]));
    assert_eq!(2.0 * a, a * 2.0);
    assert_eq!(a / 2.0, a * 0.5);
    assert_eq!(3i64 * Quaternion::from([1i64, 1, 1, 1]), Quaternion::from([3, 3, 3, 3]));
}

#[test]
fn compound_assignment() {
    let a = Octonion::from([1.0f32, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);
    let b = Octonion::<f32>::basis(5);
    let mut m = a;
    m += b;
    m -= b;
    assert_eq!(m, a);
    m *= b;
    assert_eq!(m, a * b);
    m /= b;
    for i in 0..8 {
        assert!((m.coeff(i) - a.coeff(i)).abs() < 1e-5);
    }
    m *= 2.0;
    m /= 2.0;
}

#[test]
fn division_undoes_multiplication_on_the_right() {
    let a: Octonion<f64> = Octonion::from([1.0, 2.0, 0.0, -1.0, 3.0, 0.5, 0.0, 1.0]);
    let b: Octonion<f64> = Octonion::from([0.0, 1.0, -2.0, 0.0, 1.0, 0.0, 4.0, -1.0]);
    let back = (a * b) / b - a;
    for i in 0..8 {
        assert!(back.coeff(i).abs() < 1e-12);
    }
    assert_eq!(a / a, Octonion::one());
}

#[test]
fn sums_and_associative_products() {
    let v = [Octonion::<i64>::basis(1), Octonion::basis(2), Octonion::one()];
    assert_eq!(v.iter().sum::<Octonion<i64>>(), Octonion::from([1, 1, 1, 0, 0, 0, 0, 0]));
    let q = [Quaternion::<i64>::basis(1), Quaternion::basis(2)];
    assert_eq!(q.iter().product::<Quaternion<i64>>(), Quaternion::basis(3));
    assert_eq!(q.into_iter().product::<Quaternion<i64>>(), Quaternion::basis(3));
}

#[test]
fn display_reads_like_math() {
    let a = Octonion::from([1i64, 2, 0, -1, 0, 0, 0, -3]);
    assert_eq!(a.to_string(), "1 + 2e₁ - e₃ - 3e₇");
    assert_eq!(format!("{a:#}"), "1 + 2*e1 - e3 - 3*e7");
    assert_eq!(Octonion::<i64>::zero().to_string(), "0");
    assert_eq!((-Octonion::<i64>::basis(5)).to_string(), "-e₅");
    let s = Sedenion::<i64>::basis(12) * 4;
    assert_eq!(s.to_string(), "4e₁₂");
    let q: Quaternion<f64> = Quaternion::from([0.5, -1.0 / 3.0, 0.0, 1.0]);
    assert_eq!(format!("{q:.2}"), "0.50 - 0.33e₁ + e₃");
}
