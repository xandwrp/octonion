#![cfg(feature = "e8")]

use std::collections::HashSet;

use octonion::e8::{Integral, IntegralOctonion as Z, Order, Order1, Order2, Order3, Order4, Order5, Order6, Order7};
use octonion::prelude::*;

macro_rules! every_order {
    ($f:ident) => {{
        $f::<Order1>();
        $f::<Order2>();
        $f::<Order3>();
        $f::<Order4>();
        $f::<Order5>();
        $f::<Order6>();
        $f::<Order7>();
    }};
}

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

    fn unit<O: Order>(&mut self, units: &[Integral<O>]) -> Integral<O> {
        units[(self.next() % 240) as usize]
    }

    fn point<O: Order>(&mut self, units: &[Integral<O>]) -> Integral<O> {
        (0..6).map(|_| self.unit(units) * self.small()).sum()
    }

    fn float(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 * 20.0 - 10.0
    }
}

fn units<O: Order>() -> Vec<Integral<O>> {
    Integral::<O>::units().collect()
}

fn blocks_through_zero(code: [u8; 16]) -> Vec<u8> {
    let mut b: Vec<u8> = code.into_iter().filter(|w| w.count_ones() == 4 && w & 1 == 1).collect();
    b.sort();
    b
}

fn mask(s: &str) -> u8 {
    s.bytes().fold(0, |m, c| m | 1 << (c - b'0'))
}

#[test]
fn codes_match_the_brute_force_search() {
    let expected = [
        "0123 0145 0346 0256 0247 0357 0167",
        "0123 0345 0246 0156 0147 0257 0367",
        "0123 0245 0146 0356 0347 0157 0267",
        "0235 0145 0136 0246 0127 0347 0567",
        "0234 0145 0126 0356 0137 0257 0467",
        "0134 0125 0246 0356 0237 0457 0167",
        "0124 0135 0236 0456 0347 0257 0167",
    ];
    let codes = [Order1::CODE, Order2::CODE, Order3::CODE, Order4::CODE, Order5::CODE, Order6::CODE, Order7::CODE];
    for (code, want) in codes.iter().zip(expected) {
        let mut want: Vec<u8> = want.split(' ').map(mask).collect();
        want.sort();
        assert_eq!(blocks_through_zero(*code), want);
        assert_eq!(&code[..2], &[0x00, 0xFF]);
        assert!(code[2..9].iter().zip(&code[9..]).all(|(a, b)| *a == !*b));
    }
    let distinct: HashSet<Vec<u8>> = codes.iter().map(|c| blocks_through_zero(*c)).collect();
    assert_eq!(distinct.len(), 7);
}

fn distinct_units<O: Order>() {
    let u = units::<O>();
    let set: HashSet<_> = u.iter().copied().collect();
    assert_eq!(set.len(), 240);
    assert!(u.iter().all(|x| x.is_unit() && Integral::<O>::from_doubled(x.doubled()) == Some(*x)));
    assert!(u.iter().all(|x| set.contains(&x.conj()) && set.contains(&-*x)));
}

#[test]
fn there_are_240_distinct_units() {
    every_order!(distinct_units);
}

fn theta<O: Order>() {
    let mut by_norm = [0usize; 3];
    let mut v = [0i64; 8];
    fn walk<O: Order>(i: usize, v: &mut [i64; 8], by_norm: &mut [usize; 3]) {
        if i == 8 {
            let s: i64 = v.iter().map(|x| x * x).sum();
            if s <= 8 && s % 4 == 0 && Integral::<O>::from_doubled(Octonion::from(*v)).is_some() {
                by_norm[(s / 4) as usize] += 1;
            }
            return;
        }
        for x in -2..=2 {
            v[i] = x;
            walk::<O>(i + 1, v, by_norm);
        }
    }
    walk::<O>(0, &mut v, &mut by_norm);
    assert_eq!(by_norm, [1, 240, 2160], "{:?}", O::default());
}

#[test]
fn theta_series_is_e8() {
    every_order!(theta);
}

fn unit_closure<O: Order>() {
    let u = units::<O>();
    let set: HashSet<_> = u.iter().copied().collect();
    for a in &u {
        for b in &u {
            let p = *a * *b;
            assert!(set.contains(&p), "{a:?} * {b:?}");
            assert!((0..8).all(|i| (a.doubled() * b.doubled())[i] % 2 == 0));
        }
    }
}

#[test]
fn units_are_closed_under_multiplication() {
    every_order!(unit_closure);
}

fn ring<O: Order>() {
    let u = units::<O>();
    let mut r = Rng(0x9E3779B97F4A7C15 ^ u64::from(O::K));
    for _ in 0..1000 {
        let (a, b, c) = (r.point(&u), r.point(&u), r.point(&u));
        let p = a * b;
        assert_eq!(Integral::<O>::from_doubled(p.doubled()), Some(p));
        assert_eq!(Integral::<O>::from_doubled((a + b).doubled()), Some(a + b));
        assert_eq!(p.norm(), a.norm() * b.norm());
        assert_eq!(p.conj(), b.conj() * a.conj());
        assert_eq!(c * (a * (c * b)), ((c * a) * c) * b);
        assert_eq!((a * a) * b, a * (a * b));
    }
}

#[test]
fn lattice_is_a_ring_with_multiplicative_norm() {
    every_order!(ring);
}

#[test]
fn orders_overlap_but_differ() {
    let all = [
        units::<Order1>().iter().map(|x| x.doubled().to_array()).collect::<HashSet<_>>(),
        units::<Order2>().iter().map(|x| x.doubled().to_array()).collect(),
        units::<Order3>().iter().map(|x| x.doubled().to_array()).collect(),
        units::<Order4>().iter().map(|x| x.doubled().to_array()).collect(),
        units::<Order5>().iter().map(|x| x.doubled().to_array()).collect(),
        units::<Order6>().iter().map(|x| x.doubled().to_array()).collect(),
        units::<Order7>().iter().map(|x| x.doubled().to_array()).collect(),
    ];
    for i in 0..7 {
        for j in 0..7 {
            if i != j {
                assert_eq!(all[i].intersection(&all[j]).count(), 16 + 2 * 16, "orders {} and {}", i + 1, j + 1);
            }
        }
    }
    for u in units::<Order1>() {
        let back = u.to_order::<Order4>().and_then(|x| x.to_order::<Order1>());
        assert!(back.is_none() || back == Some(u));
    }
    assert_eq!(Z::E5.to_order::<Order6>(), Some(Integral::<Order6>::E5));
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

fn quantizer<O: Order>() {
    let u = units::<O>();
    let mut r = Rng(0xD1B54A32D192ED03 ^ u64::from(O::K));
    for _ in 0..2000 {
        let x = Octonion::<f64>::from_fn(|_| r.float());
        let q = Integral::<O>::nearest(x).unwrap();
        assert_eq!(Integral::<O>::from_doubled(q.doubled()), Some(q));
        let d = |p: Integral<O>| (Octonion::<f64>::from(p) - x).norm_sqr();
        assert!(d(q) <= 0.5 + 1e-9, "{x:?} -> {q:?} at {}", d(q));
        assert!(u.iter().all(|&e| d(q + e) >= d(q) - 1e-12));
        assert_eq!(Integral::<O>::nearest(Octonion::from(q)), Some(q));
    }
}

#[test]
fn nearest_is_within_the_covering_radius() {
    every_order!(quantizer);
    assert_eq!(Z::nearest(octonion(f64::NAN, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)), None);
    assert_eq!(Z::nearest(Octonion::from_re(1e300)), None);
}

fn division<O: Order>() {
    let u = units::<O>();
    let mut r = Rng(0x2545F4914F6CDD1D ^ u64::from(O::K));
    for _ in 0..1000 {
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
fn division_with_remainder_shrinks_the_norm() {
    every_order!(division);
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
    assert_eq!(format!("{:?}", Integral::<Order3>::E1), "Integral<Order3>[0, 1, 0, 0, 0, 0, 0, 0]");
    assert_eq!(Z::E3.to_string(), "e₃");
    assert_eq!(Z::default(), Z::ONE);
    assert_eq!(Octonion::<f64>::from(h).re(), 0.5);
    let consts = [Z::ONE, Z::E1, Z::E2, Z::E3, Z::E4, Z::E5, Z::E6, Z::E7];
    for (i, c) in consts.iter().enumerate() {
        assert_eq!(*c, Z::from(Octonion::<i64>::basis(i)));
    }
}

#[test]
fn operators_agree() {
    let h = Z::from_doubled(octonion(1, 1, 1, 1, 0, 0, 0, 0)).unwrap();
    let a = Z::from(octonion(2, -1, 0, 3, 0, 1, 0, 0));
    assert_eq!(3 * h, h * 3);
    let mut x = a;
    x += h;
    assert_eq!(x, a + h);
    x -= h;
    assert_eq!(x, a);
    x *= h;
    assert_eq!(x, a * h);
    assert_eq!(a.div_rem(Z::ZERO), None);
    assert_eq!(Octonion::<f32>::from(h), octonion(0.5f32, 0.5, 0.5, 0.5, 0.0, 0.0, 0.0, 0.0));
}
