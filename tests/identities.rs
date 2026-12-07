use octonion::*;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn small(&mut self) -> i64 {
        (self.next() % 11) as i64 - 5
    }

    fn any<A: Coords<Scalar = i64>>(&mut self) -> A {
        A::from_fn(|_| self.small())
    }
}

const RUNS: usize = 500;

fn rng() -> Rng {
    Rng(0x9e37_79b9_7f4a_7c15)
}

fn is_associative<A: Associative>() {}
fn is_alternative<A: Alternative>() {}
fn is_power_associative<A: PowerAssociative>() {}
fn is_commutative<A: Commutative>() {}
fn is_division<A: Division>() {}

#[test]
fn property_ladder_resolves() {
    is_associative::<i64>();
    is_commutative::<Complex<i64>>();
    is_associative::<Complex<i64>>();
    is_associative::<Quaternion<i64>>();
    is_alternative::<Octonion<i64>>();
    is_power_associative::<Sedenion<i64>>();
    is_division::<Octonion<f64>>();
}

#[test]
fn dimensions() {
    assert_eq!(Complex::<i64>::DIM, 2);
    assert_eq!(Quaternion::<i64>::DIM, 4);
    assert_eq!(Octonion::<i64>::DIM, 8);
    assert_eq!(Sedenion::<i64>::DIM, 16);
}

#[test]
fn array_round_trip() {
    let v = [1i64, 2, 3, 4, 5, 6, 7, 8];
    let o = Octonion::from(v);
    for (i, x) in v.iter().enumerate() {
        assert_eq!(o.coeff(i), *x);
    }
    assert_eq!(<[i64; 8]>::from(o), v);
}

#[test]
fn units_square_to_minus_one() {
    for n in 1..8 {
        let e = Octonion::<i64>::basis(n);
        assert_eq!(e * e, -Octonion::one());
    }
}

#[test]
fn distinct_units_anticommute_onto_a_third_unit() {
    for a in 1..8 {
        for b in 1..8 {
            if a == b {
                continue;
            }
            let ea = Octonion::<i64>::basis(a);
            let eb = Octonion::<i64>::basis(b);
            let p = ea * eb;
            assert_eq!(p, -(eb * ea));
            let hits: Vec<usize> = (0..8).filter(|&i| p.coeff(i) != 0).collect();
            assert_eq!(hits.len(), 1);
            let c = hits[0];
            assert!(c != 0 && c != a && c != b);
            assert_eq!(p.coeff(c).abs(), 1);
        }
    }
}

#[test]
fn complex_matches_textbook() {
    let a = Complex::from([3i64, 4]);
    let b = Complex::from([1i64, -2]);
    assert_eq!(a * b, Complex::from([11, -2]));
    assert_eq!(a.commutator(b), Complex::zero());
}

#[test]
fn quaternions_associate() {
    let mut r = rng();
    for _ in 0..RUNS {
        let (a, b, c): (Quaternion<i64>, Quaternion<i64>, Quaternion<i64>) = (r.any(), r.any(), r.any());
        assert!(a.associator(b, c).is_zero());
    }
}

#[test]
fn quaternions_do_not_commute() {
    let i = Quaternion::<i64>::basis(1);
    let j = Quaternion::<i64>::basis(2);
    assert!(!i.commutator(j).is_zero());
}

#[test]
fn octonions_do_not_associate() {
    let mut r = rng();
    let found = (0..RUNS).any(|_| {
        let (a, b, c): (Octonion<i64>, Octonion<i64>, Octonion<i64>) = (r.any(), r.any(), r.any());
        !a.associator(b, c).is_zero()
    });
    assert!(found);
}

#[test]
fn octonions_are_alternative_and_flexible() {
    let mut r = rng();
    for _ in 0..RUNS {
        let (a, b): (Octonion<i64>, Octonion<i64>) = (r.any(), r.any());
        assert!(a.associator(a, b).is_zero());
        assert!(a.associator(b, b).is_zero());
        assert!(a.associator(b, a).is_zero());
    }
}

#[test]
fn octonions_satisfy_moufang() {
    let mut r = rng();
    for _ in 0..RUNS {
        let (x, y, z): (Octonion<i64>, Octonion<i64>, Octonion<i64>) = (r.any(), r.any(), r.any());
        assert_eq!(z * (x * (z * y)), ((z * x) * z) * y);
        assert_eq!(x * (z * (y * z)), ((x * z) * y) * z);
        assert_eq!((z * x) * (y * z), (z * (x * y)) * z);
    }
}

#[test]
fn octonion_norm_is_multiplicative() {
    let mut r = rng();
    for _ in 0..RUNS {
        let (a, b): (Octonion<i64>, Octonion<i64>) = (r.any(), r.any());
        assert_eq!((a * b).norm_sqr(), a.norm_sqr() * b.norm_sqr());
    }
}

#[test]
fn octonion_conjugate_reverses_products() {
    let mut r = rng();
    for _ in 0..RUNS {
        let (a, b): (Octonion<i64>, Octonion<i64>) = (r.any(), r.any());
        assert_eq!((a * b).conj(), b.conj() * a.conj());
        assert_eq!(a * a.conj(), Octonion::from_re(a.norm_sqr()));
    }
}

#[test]
fn octonion_inverse_cancels_from_either_side() {
    let mut r = rng();
    for _ in 0..RUNS {
        let a: Octonion<f64> = Octonion::from_fn(|_| r.small() as f64);
        let b: Octonion<f64> = Octonion::from_fn(|_| r.small() as f64);
        let Some(ai) = a.inv() else { continue };
        let left = ai * (a * b) - b;
        let right = (b * a) * ai - b;
        for i in 0..8 {
            assert!(left.coeff(i).abs() < 1e-9);
            assert!(right.coeff(i).abs() < 1e-9);
        }
    }
    assert_eq!(Octonion::<f64>::zero().inv(), None);
}

#[test]
fn sedenions_are_power_associative() {
    let mut r = rng();
    for _ in 0..RUNS {
        let a: Sedenion<i64> = r.any();
        assert!(a.associator(a, a).is_zero());
    }
}

#[test]
fn sedenions_lose_alternativity_and_composition() {
    let mut r = rng();
    let mut alt_broke = false;
    let mut norm_broke = false;
    for _ in 0..RUNS {
        let (a, b): (Sedenion<i64>, Sedenion<i64>) = (r.any(), r.any());
        alt_broke |= !a.associator(a, b).is_zero();
        norm_broke |= (a * b).norm_sqr() != a.norm_sqr() * b.norm_sqr();
    }
    assert!(alt_broke);
    assert!(norm_broke);
}

#[test]
fn multiplication_table_is_pinned() {
    let triples = [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)];
    let e = Octonion::<i64>::basis;
    for (a, b, c) in triples {
        assert_eq!(e(a) * e(b), e(c));
        assert_eq!(e(b) * e(c), e(a));
        assert_eq!(e(c) * e(a), e(b));
    }
}

#[test]
fn debug_is_flat() {
    let o = Octonion::from([1i64, 2, 3, 4, 5, 6, 7, 8]);
    assert_eq!(format!("{o:?}"), "Octonion[1, 2, 3, 4, 5, 6, 7, 8]");
    assert_eq!(format!("{:?}", Quaternion::from([1i64, 0, 0, -1])), "Quaternion[1, 0, 0, -1]");
    let big: CD<Sedenion<i64>> = CD::from_halves(Sedenion::one(), Sedenion::zero());
    assert!(format!("{big:?}").starts_with("CD32["));
    let split: CD<Sedenion<i64>, Plus> = CD::from_halves(Sedenion::one(), Sedenion::zero());
    assert!(format!("{split:?}").starts_with("SplitCD32["));
    assert_eq!(format!("{:?}", SplitOctonion::<i64>::basis(4)), "SplitOctonion[0, 0, 0, 0, 1, 0, 0, 0]");
    assert_eq!(format!("{:?}", Complex::<i64>::I), "Complex[0, 1]");
    assert_eq!(format!("{:?}", SplitComplex::<i64>::I), "SplitComplex[0, 1]");
    assert_eq!(format!("{:?}", SplitQuaternion::<i64>::ONE), "SplitQuaternion[1, 0, 0, 0]");
    assert!(format!("{:?}", Sedenion::<i64>::ONE).starts_with("Sedenion[1, 0, "));
}

#[test]
fn layout_is_a_flat_array() {
    assert_eq!(core::mem::size_of::<Octonion<f32>>(), core::mem::size_of::<[f32; 8]>());
    assert_eq!(core::mem::align_of::<Octonion<f64>>(), core::mem::align_of::<f64>());
}

#[test]
fn default_is_the_identity() {
    assert_eq!(Octonion::<i64>::default(), Octonion::one());
    assert_eq!(SplitQuaternion::<f64>::default(), SplitQuaternion::one());
    #[derive(Default)]
    struct Transform {
        rot: Quaternion<f32>,
    }
    let v = Quaternion::<f32>::from([0.0, 1.0, 2.0, 3.0]);
    let t = Transform::default();
    assert_eq!(t.rot * v * t.rot.conj(), v);
}
