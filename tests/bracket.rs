use std::collections::HashSet;

use octonion::*;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn any<A: Coords<Scalar = i64>>(&mut self) -> A {
        A::from_fn(|_| (self.next() % 7) as i64 - 3)
    }

    fn many<A: Coords<Scalar = i64>>(&mut self, n: usize) -> Vec<A> {
        (0..n).map(|_| self.any()).collect()
    }
}

fn rng() -> Rng {
    Rng(0x2545_f491_4f6c_dd1d)
}

#[test]
fn named_shapes_render_readably() {
    assert_eq!(Tree::left(4).to_string(), "(((a b) c) d)");
    assert_eq!(Tree::right(4).to_string(), "(a (b (c d)))");
    assert_eq!(Tree::balanced(4).to_string(), "((a b) (c d))");
    assert_eq!(Tree::left(1).to_string(), "a");
    assert_eq!(format!("{:?}", Tree::left(3)), "Tree(\"((a b) c)\")");
    assert_eq!(Tree::right(27).to_string().matches('x').count(), 27);
}

#[test]
fn catalan_counts_and_distinct_shapes() {
    for (n, want) in [(1, 1), (2, 1), (3, 2), (4, 5), (5, 14), (6, 42), (7, 132)] {
        assert_eq!(Tree::count(n), want);
        let shapes: HashSet<Tree> = Tree::all(n).collect();
        assert_eq!(shapes.len() as u128, want);
        assert_eq!(Tree::all(n).count() as u128, want);
    }
    assert!(Tree::nth(4, 5).is_none());
    assert!(Tree::count(MAX_OPERANDS) > u64::MAX as u128);
}

#[test]
fn parse_round_trips_every_shape() {
    for n in 1..=7 {
        for t in Tree::all(n) {
            assert_eq!(Tree::parse(&t.to_string()), Ok(t));
        }
    }
    assert_eq!(Tree::parse("  ( (p q)\n r )  "), Ok(Tree::left(3)));
    assert_eq!(Tree::parse("(first (second third))"), Ok(Tree::right(3)));
}

#[test]
fn splits_describe_the_same_shapes() {
    assert_eq!(Tree::from_splits(&[2, 1, 1]), Ok(Tree::balanced(4)));
    assert_eq!(Tree::from_splits(&[3, 2, 1]), Ok(Tree::left(4)));
    assert_eq!(Tree::from_splits(&[]), Ok(Tree::left(1)));
    assert_eq!(Tree::balanced(4).splits().collect::<Vec<_>>(), [2, 1, 1]);
}

#[test]
fn error_messages() {
    let msg = |r: Result<Tree, BracketError>| r.unwrap_err().to_string();
    assert_eq!(
        msg(Tree::parse("")),
        "a bracketing needs at least one value; write one like `((a b) c)`"
    );
    assert_eq!(msg(Tree::parse("((a b) c")), "the `(` at column 1 is never closed");
    assert_eq!(
        msg(Tree::parse("a)")),
        "unexpected text at column 2 after the bracketing ended; wrap everything in one outer pair, like `((a b) c)`"
    );
    assert_eq!(
        msg(Tree::parse("(a b c)")),
        "the parentheses at column 1 hold more than two items; nest them in pairs, like `((a b) c)`"
    );
    assert_eq!(
        msg(Tree::parse("((a) b)")),
        "the parentheses at column 2 hold one item; each pair must hold exactly two items, like `(a b)`"
    );
    assert_eq!(
        msg(Tree::parse("(() b)")),
        "the parentheses at column 2 are empty; each pair must hold exactly two items, like `(a b)`"
    );
    assert_eq!(
        msg(Tree::parse("a b")),
        "unexpected text at column 3 after the bracketing ended; wrap everything in one outer pair, like `((a b) c)`"
    );
    assert_eq!(
        msg(Tree::parse("(a )b)")),
        "the parentheses at column 1 hold one item; each pair must hold exactly two items, like `(a b)`"
    );
    assert_eq!(
        msg(Tree::parse(")")),
        "unexpected `)` at column 1: there is no `(` for it to close"
    );
    assert_eq!(
        msg(Tree::from_splits(&[3, 3, 1])),
        "split 3 at index 1 cannot divide a group of 3 values; it must be between 1 and 2"
    );
    assert_eq!(
        msg(Tree::from_splits(&[1; 64])),
        "a `Tree` holds at most 64 values; use `Bracketing::Left`, `Right` or `Balanced` for longer products"
    );
    let wide = format!("{})", "(a ".repeat(64) + "a" + &" a)".repeat(63));
    assert_eq!(Tree::parse(&wide), Err(BracketError::TooMany));

    let xs = [Quaternion::<i64>::one(); 4];
    let err = xs.product_with(Tree::left(3)).unwrap_err();
    assert_eq!(err.to_string(), "the bracketing groups 3 values, but 4 were given");
    let one = [Quaternion::<i64>::one()];
    assert_eq!(
        one.product_with(Tree::left(2)).unwrap_err().to_string(),
        "the bracketing groups 2 values, but 1 was given"
    );
}

#[test]
fn bracketings_compute_what_they_say() {
    let mut r = rng();
    for _ in 0..200 {
        let v: Vec<Octonion<i64>> = r.many(4);
        let (a, b, c, d) = (v[0], v[1], v[2], v[3]);
        assert_eq!(v.product_with(Bracketing::Left), Ok(((a * b) * c) * d));
        assert_eq!(v.product_with(Bracketing::Right), Ok(a * (b * (c * d))));
        assert_eq!(v.product_with(Bracketing::Balanced), Ok((a * b) * (c * d)));
        let t = Tree::parse("(a ((b c) d))").unwrap();
        assert_eq!(v.product_with(t), Ok(a * ((b * c) * d)));
        for shape in [Bracketing::Left, Bracketing::Right, Bracketing::Balanced] {
            assert_eq!(v.product_with(shape), v.product_with(shape.tree(4)));
        }
    }
}

#[test]
fn empty_and_single_products() {
    let none: [Octonion<i64>; 0] = [];
    assert_eq!(none.product_with(Bracketing::Left), Ok(Octonion::one()));
    assert_eq!(none.product_with(Bracketing::Right), Ok(Octonion::one()));
    assert_eq!(none.product_with(Bracketing::Balanced), Ok(Octonion::one()));
    let x = Octonion::<i64>::basis(3);
    assert_eq!([x].product_with(Tree::left(1)), Ok(x));
}

#[test]
fn associative_algebras_ignore_bracketing() {
    let mut r = rng();
    for _ in 0..20 {
        let v: Vec<Quaternion<i64>> = r.many(6);
        let want = v.product();
        for t in Tree::all(6) {
            assert_eq!(v.product_with(t), Ok(want));
        }
    }
}

#[test]
fn octonion_bracketings_disagree() {
    let mut r = rng();
    let found = (0..200).any(|_| {
        let v: Vec<Octonion<i64>> = r.many(3);
        v.product_with(Bracketing::Left) != v.product_with(Bracketing::Right)
    });
    assert!(found);
}

fn is_associative<A: Associative>(_: &A) {}

#[test]
fn artin_spans_associate_exactly() {
    let mut r = rng();
    for _ in 0..50 {
        let (a, b): (Octonion<i64>, Octonion<i64>) = (r.any(), r.any());
        artin(a, b, |x, y| {
            is_associative(&x);
            let words = [x, y, x * y, y.conj(), x + y, x - y.scale(2)];
            let want = words.product();
            for t in Tree::all(words.len()) {
                assert_eq!(words.product_with(t), Ok(want));
            }
            assert_eq!(
                want.get(),
                words.map(Span::get).product_with(Bracketing::Left).unwrap()
            );
        });
    }
}

#[test]
fn artin_hands_back_plain_values() {
    let a = Octonion::<i64>::basis(1);
    let b = Octonion::<i64>::basis(2);
    let p: Octonion<i64> = artin(a, b, |x, y| (x * y * x).get());
    assert_eq!(p, (a * b) * a);
}

#[test]
fn artin_inverse_stays_inside() {
    let a = Octonion::<f64>::from([1.0, 2.0, 0.0, -1.0, 3.0, 0.5, 0.0, 1.0]);
    let b = Octonion::<f64>::from([0.0, 1.0, -2.0, 0.0, 1.0, 0.0, 4.0, -1.0]);
    artin(a, b, |x, y| {
        let back = (x.inv().unwrap() * (x * y)).get() - y.get();
        for i in 0..8 {
            assert!(back.coeff(i).abs() < 1e-12);
        }
    });
}

#[test]
fn error_columns_count_characters() {
    assert_eq!(Tree::parse("(α β γ)").unwrap_err(), BracketError::ExtraItem { at: 0 });
    assert_eq!(Tree::parse("((αβ γ) δ").unwrap_err(), BracketError::Unclosed { at: 0 });
    assert_eq!(Tree::parse("(αβ γ))").unwrap_err(), BracketError::Trailing { at: 6 });
    let err = Tree::parse("(αβ (γ))").unwrap_err();
    assert_eq!(err, BracketError::SingleItem { at: 4 });
    assert!(err.to_string().contains("column 5"));
}

#[test]
fn unclosed_at_every_stage() {
    assert_eq!(Tree::parse("(").unwrap_err(), BracketError::Unclosed { at: 0 });
    assert_eq!(Tree::parse("( a").unwrap_err(), BracketError::Unclosed { at: 0 });
    assert_eq!(Tree::parse("x (").unwrap_err(), BracketError::Trailing { at: 2 });
    assert_eq!(Tree::parse("((a b)").unwrap_err(), BracketError::Unclosed { at: 0 });
}

#[test]
fn bracketing_tree_passes_through() {
    let t = Tree::right(4);
    assert_eq!(Bracketing::Tree(t).tree(4), t);
}

#[test]
#[should_panic(expected = "the bracketing groups 3 values, but 4 were given")]
fn bracketing_tree_mismatch_panics() {
    let _ = Bracketing::Tree(Tree::left(3)).tree(4);
}

#[test]
fn spans_forward_the_algebra() {
    let a = Octonion::<i64>::from([3, 1, 0, -2, 0, 4, 0, 1]);
    let b = Octonion::<i64>::basis(5);
    artin(a, b, |x, y| {
        #[allow(clippy::clone_on_copy)]
        let c = x.clone();
        assert_eq!(c, x);
        assert_eq!((-x).get(), -a);
        assert_eq!(x.re(), 3);
        assert_eq!(x.im().get(), a.im());
        assert_eq!(x.norm_sqr(), a.norm_sqr());
        assert_eq!(x.sum_sq(), a.sum_sq());
        let r = Span::from_re(7);
        assert_eq!((r * y).get(), b * 7);
        assert_eq!(format!("{y:?}"), format!("Span({b:?})"));
        assert_ne!(x, y);
    });
}
