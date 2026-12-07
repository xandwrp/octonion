use octonion::*;

type S = SplitOctonion<i64>;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> i64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % 11) as i64 - 5
    }

    fn split(&mut self) -> S {
        S::from_fn(|_| self.next())
    }
}

#[test]
fn units_square_to_the_signature() {
    for n in 1..8 {
        let want = if n < 4 { -1 } else { 1 };
        assert_eq!(S::basis(n) * S::basis(n), S::from_re(want), "e{n}");
    }
    let j = SplitComplex::<i64>::new(0, 1);
    assert_eq!(j * j, SplitComplex::one());
    let q = SplitQuaternion::<i64>::basis;
    assert_eq!(q(1) * q(1), -SplitQuaternion::one());
    assert_eq!(q(2) * q(2), SplitQuaternion::one());
    assert_eq!(q(3) * q(3), SplitQuaternion::one());
}

#[test]
fn norm_is_indefinite_and_multiplies() {
    let mut r = Rng(0x9E3779B97F4A7C15);
    assert_eq!(S::from([1, 2, 0, 0, 3, 0, 0, 0]).norm_sqr(), 1 + 4 - 9);
    for _ in 0..500 {
        let (a, b) = (r.split(), r.split());
        assert_eq!((a * b).norm_sqr(), a.norm_sqr() * b.norm_sqr());
        assert_eq!(a * a.conj(), S::from_re(a.norm_sqr()));
    }
}

#[test]
fn split_octonions_keep_the_octonion_laws() {
    let mut r = Rng(0xD1B54A32D192ED03);
    for _ in 0..500 {
        let (x, y, z) = (r.split(), r.split(), r.split());
        assert!(x.associator(x, y).is_zero());
        assert!(x.associator(y, y).is_zero());
        assert!(x.associator(y, x).is_zero());
        assert_eq!(z * (x * (z * y)), ((z * x) * z) * y);
        assert_eq!((x * y).conj(), y.conj() * x.conj());
        assert_eq!(x.associator(y, z), -y.associator(x, z));
    }
    let e = S::basis;
    assert!(!e(1).associator(e(2), e(4)).is_zero());
}

#[test]
fn zero_divisors_and_null_values() {
    let l = S::basis(4);
    let (p, m) = (S::one() + l, S::one() - l);
    assert_eq!(p * m, S::zero());
    assert_eq!(p.norm_sqr(), 0);
    let f = SplitOctonion::<f64>::one() + SplitOctonion::basis(5);
    assert_eq!(f.inv(), None);
    let g = SplitOctonion::<f64>::from([2.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]);
    let gi = g.inv().unwrap();
    let back = g * gi - SplitOctonion::one();
    assert!((0..8).all(|i| back.coeff(i).abs() < 1e-15), "{back:?}");
}

#[test]
fn split_values_work_in_artin_scopes() {
    let mut r = Rng(0x2545F4914F6CDD1D);
    let (a, b) = (r.split(), r.split());
    let w = artin(a, b, |x, y| [x, y, x * y, y, x].product().get());
    assert_eq!(w, (((a * b) * (a * b)) * b) * a);
}

#[test]
fn split_values_print_like_any_other() {
    let s = S::from([1, 0, 0, 0, -2, 0, 0, 1]);
    assert_eq!(s.to_string(), "1 - 2e₄ + e₇");
    assert_eq!(format!("{s:?}"), "SplitOctonion[1, 0, 0, 0, -2, 0, 0, 1]");
    let a: [i64; 8] = s.into();
    assert_eq!(S::from(a), s);
    assert_eq!(s * 3, S::from([3, 0, 0, 0, -6, 0, 0, 3]));
}
