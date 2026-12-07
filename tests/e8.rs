#![cfg(feature = "e8")]

use std::collections::HashSet;

use octonion::e8::IntegralOctonion as Z;
use octonion::prelude::*;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn small(&mut self) -> i64 {
        (self.next() % 7) as i64 - 3
    }

    fn unit(&mut self, units: &[Z]) -> Z {
        units[(self.next() % 240) as usize]
    }

    fn point(&mut self, units: &[Z]) -> Z {
        (0..6).map(|_| self.unit(units) * self.small()).sum()
    }

    fn float(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 * 20.0 - 10.0
    }
}

fn units() -> Vec<Z> {
    Z::units().collect()
}

#[test]
fn there_are_240_distinct_units() {
    let u = units();
    let set: HashSet<Z> = u.iter().copied().collect();
    assert_eq!(set.len(), 240);
    assert!(u.iter().all(|x| x.is_unit() && Z::from_doubled(x.doubled()) == Some(*x)));
    assert!(u.iter().all(|x| set.contains(&x.conj()) && set.contains(&-*x)));
}

#[test]
fn theta_series_is_e8() {
    let mut by_norm = [0usize; 3];
    let mut v = [0i64; 8];
    fn walk(i: usize, v: &mut [i64; 8], by_norm: &mut [usize; 3]) {
        if i == 8 {
            let s: i64 = v.iter().map(|x| x * x).sum();
            if s <= 8 && s % 4 == 0 && Z::from_doubled(Octonion::from(*v)).is_some() {
                by_norm[(s / 4) as usize] += 1;
            }
            return;
        }
        for x in -2..=2 {
            v[i] = x;
            walk(i + 1, v, by_norm);
        }
    }
    walk(0, &mut v, &mut by_norm);
    assert_eq!(by_norm, [1, 240, 2160]);
}

#[test]
fn units_are_closed_under_multiplication() {
    let u = units();
    let set: HashSet<Z> = u.iter().copied().collect();
    for a in &u {
        for b in &u {
            let p = *a * *b;
            assert!(set.contains(&p), "{a:?} * {b:?}");
            assert!((0..8).all(|i| (a.doubled() * b.doubled())[i] % 2 == 0));
        }
    }
}

#[test]
fn lattice_is_a_ring_with_multiplicative_norm() {
    let u = units();
    let mut r = Rng(0x9E3779B97F4A7C15);
    for _ in 0..2000 {
        let (a, b, c) = (r.point(&u), r.point(&u), r.point(&u));
        let p = a * b;
        assert_eq!(Z::from_doubled(p.doubled()), Some(p));
        assert_eq!(Z::from_doubled((a + b).doubled()), Some(a + b));
        assert_eq!(p.norm(), a.norm() * b.norm());
        assert_eq!(p.conj(), b.conj() * a.conj());
        assert_eq!(c * (a * (c * b)), ((c * a) * c) * b);
        assert_eq!((a * a) * b, a * (a * b));
    }
}

#[test]
fn integers_and_hurwitz_quaternions_are_inside() {
    let x = Z::from(octonion(3, -1, 4, 1, -5, 9, -2, 6));
    assert_eq!(x.to_integer(), Some(octonion(3, -1, 4, 1, -5, 9, -2, 6)));
    assert!(Z::from_doubled(octonion(1, 1, 1, 1, 0, 0, 0, 0)).unwrap().is_unit());
    assert!(Z::from_doubled(octonion(1, -1, 1, -1, 0, 0, 0, 0)).is_some());
    assert!(Z::from_doubled(octonion(1, 0, 1, 0, 1, 0, 1, 0)).is_none(), "Kirmse's block 0246 is not in this order");
    assert!(Z::from_doubled(octonion(1, 1, 1, 1, 1, 1, 1, 1)).is_some());
    assert!(Z::from_doubled(octonion(2, 1, 1, 1, 1, 0, 0, 0)).is_none());
}

#[test]
fn nearest_is_within_the_covering_radius() {
    let u = units();
    let mut r = Rng(0xD1B54A32D192ED03);
    for _ in 0..5000 {
        let x = Octonion::<f64>::from_fn(|_| r.float());
        let q = Z::nearest(x).unwrap();
        assert_eq!(Z::from_doubled(q.doubled()), Some(q));
        let d = |p: Z| (Octonion::<f64>::from(p) - x).norm_sqr();
        assert!(d(q) <= 0.5 + 1e-9, "{x:?} -> {q:?} at {}", d(q));
        assert!(u.iter().all(|&e| d(q + e) >= d(q) - 1e-12));
        assert_eq!(Z::nearest(Octonion::from(q)), Some(q));
    }
    assert_eq!(Z::nearest(octonion(f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)), None);
    assert_eq!(Z::nearest(Octonion::from_re(1e300)), None);
}

#[test]
fn division_with_remainder_shrinks_the_norm() {
    let u = units();
    let mut r = Rng(0x2545F4914F6CDD1D);
    for _ in 0..3000 {
        let (a, b) = (r.point(&u) * 7, r.point(&u));
        if b.norm() == 0 {
            assert_eq!(a.div_rem(b), None);
            continue;
        }
        let (q, rem) = a.div_rem(b).unwrap();
        assert_eq!(q * b + rem, a);
        assert!(2 * rem.norm() <= b.norm(), "{a:?} / {b:?}: remainder norm {}", rem.norm());
    }
}

#[test]
fn units_invert() {
    for x in Z::units() {
        assert_eq!(x * x.inv().unwrap(), Z::ONE);
    }
    assert_eq!(Z::from(octonion(1, 1, 0, 0, 0, 0, 0, 0)).inv(), None);
}

#[test]
fn formatting() {
    let h = Z::from_doubled(octonion(1, -1, 0, 0, 1, 1, 0, 0)).unwrap();
    assert_eq!(h.to_string(), "½(1 - e₁ + e₄ + e₅)");
    assert_eq!(format!("{h:?}"), "IntegralOctonion[0.5, -0.5, 0, 0, 0.5, 0.5, 0, 0]");
    assert_eq!(Z::E3.to_string(), "e₃");
    assert_eq!(Z::default(), Z::ONE);
    assert_eq!(Octonion::<f64>::from(h).re(), 0.5);
    let consts = [Z::ONE, Z::E1, Z::E2, Z::E3, Z::E4, Z::E5, Z::E6, Z::E7];
    for (i, c) in consts.iter().enumerate() {
        assert_eq!(*c, Z::from(Octonion::<i64>::basis(i)));
    }
}
