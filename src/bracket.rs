use core::fmt;

use crate::algebra::{Algebra, Associative};

/// The most values one [`Tree`] can group. The named shapes in [`Bracketing`] have no limit.
pub const MAX_OPERANDS: usize = 64;

/// How to group a product of several values.
///
/// In a non-associative algebra the grouping changes the answer, so
/// [`Products::product_with`] takes one of these.
///
/// ```
/// use octonion::prelude::*;
/// let e = Octonion::<i64>::basis;
/// let xs = [e(1), e(2), e(4)];
/// assert_eq!(xs.product_with(Bracketing::Left), Ok((e(1) * e(2)) * e(4)));
/// assert_eq!(xs.product_with(Bracketing::Right), Ok(e(1) * (e(2) * e(4))));
/// ```
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
#[non_exhaustive]
pub enum Bracketing {
    /// `((a b) c) d`: a running product, the way `Iterator::reduce` folds.
    Left,
    /// `a (b (c d))`.
    Right,
    /// `(a b) (c d)`: halves, recursively. The shallowest tree.
    Balanced,
    /// Any explicit shape.
    Tree(Tree),
}

impl Bracketing {
    /// The explicit [`Tree`] this grouping gives for `operands` values.
    ///
    /// Panics if `operands` is 0 or above [`MAX_OPERANDS`], or if this is a
    /// `Tree` for a different count.
    #[must_use]
    pub fn tree(self, operands: usize) -> Tree {
        match self {
            Bracketing::Left => Tree::left(operands),
            Bracketing::Right => Tree::right(operands),
            Bracketing::Balanced => Tree::balanced(operands),
            Bracketing::Tree(t) => {
                assert!(
                    t.operands() == operands,
                    "{}",
                    BracketError::Mismatch { tree: t.operands(), given: operands }
                );
                t
            }
        }
    }
}

impl From<Tree> for Bracketing {
    fn from(t: Tree) -> Self {
        Bracketing::Tree(t)
    }
}

/// A bracketing of `n` values: a full binary tree with `n` leaves, stored inline with no allocation.
///
/// Make one from text with [`parse`](Tree::parse), from split points with
/// [`from_splits`](Tree::from_splits), by name with [`left`](Tree::left),
/// [`right`](Tree::right) and [`balanced`](Tree::balanced), or enumerate them
/// with [`all`](Tree::all). `Display` writes it back as text.
///
/// ```
/// use octonion::prelude::*;
/// let t = Tree::parse("((a b) (c d))").unwrap();
/// assert_eq!(t, Tree::balanced(4));
/// assert_eq!(t.to_string(), "((a b) (c d))");
/// assert_eq!(Tree::all(4).count(), 5);
/// ```
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct Tree {
    splits: [u8; MAX_OPERANDS - 1],
    len: u8,
}

impl Tree {
    /// How many values this tree groups.
    #[must_use]
    pub fn operands(&self) -> usize {
        self.len as usize + 1
    }

    /// The split points in preorder: for each internal node, how many values go to its left side.
    ///
    /// `((a b) c)` is `[2, 1]`; `(a (b c))` is `[1, 1]`. Feeding these to
    /// [`from_splits`](Tree::from_splits) gives the same tree back.
    pub fn splits(&self) -> impl ExactSizeIterator<Item = usize> + '_ {
        self.splits[..self.len as usize].iter().map(|&k| k as usize)
    }

    /// `((a b) c) ...`. Panics if `operands` is 0 or above [`MAX_OPERANDS`].
    #[must_use]
    pub fn left(operands: usize) -> Tree {
        Tree::build(operands, |m| m - 1)
    }

    /// `a (b (c ...))`. Panics if `operands` is 0 or above [`MAX_OPERANDS`].
    #[must_use]
    pub fn right(operands: usize) -> Tree {
        Tree::build(operands, |_| 1)
    }

    /// Halves, recursively; the left half takes the smaller share. Panics if `operands` is 0 or above [`MAX_OPERANDS`].
    #[must_use]
    pub fn balanced(operands: usize) -> Tree {
        Tree::build(operands, |m| m / 2)
    }

    /// How many bracketings `operands` values have: the [Catalan number](https://en.wikipedia.org/wiki/Catalan_number) `C(operands - 1)`.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// assert_eq!(Tree::count(4), 5);
    /// assert_eq!(Tree::count(10), 4862);
    /// ```
    #[must_use]
    pub fn count(operands: usize) -> u128 {
        check_operands(operands);
        CATALAN[operands - 1]
    }

    /// The bracketing at position `index` in the order [`all`](Tree::all) visits them, or `None` past the end.
    #[must_use]
    pub fn nth(operands: usize, index: u128) -> Option<Tree> {
        if index >= Tree::count(operands) {
            return None;
        }
        let mut t = Tree::empty(operands);
        unrank(operands, index, &mut t.splits, 0);
        Some(t)
    }

    /// Every bracketing of `operands` values, each exactly once.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// let shapes: Vec<String> = Tree::all(3).map(|t| t.to_string()).collect();
    /// assert_eq!(shapes, ["(a (b c))", "((a b) c)"]);
    /// ```
    pub fn all(operands: usize) -> Trees {
        Trees { operands, next: 0, end: Tree::count(operands) }
    }

    /// Rebuilds a tree from the preorder split points [`splits`](Tree::splits) returns.
    pub fn from_splits(splits: &[usize]) -> Result<Tree, BracketError> {
        if splits.len() >= MAX_OPERANDS {
            return Err(BracketError::TooMany);
        }
        let mut t = Tree::empty(splits.len() + 1);
        for (slot, &k) in t.splits.iter_mut().zip(splits) {
            *slot = k.min(u8::MAX as usize) as u8;
        }
        validate(splits, splits.len() + 1, 0)?;
        Ok(t)
    }

    /// Reads a bracketing like `((a b) c)`.
    ///
    /// Each pair of parentheses holds exactly two items; an item is any run of
    /// characters other than whitespace and parentheses, so `((x y) z)` and
    /// `((1 2) 3)` read the same. Errors say what is wrong and where.
    ///
    /// ```
    /// use octonion::prelude::*;
    /// assert_eq!(Tree::parse("(a (b c))").unwrap(), Tree::right(3));
    /// let err = Tree::parse("(a b c)").unwrap_err();
    /// assert_eq!(err.to_string(), "the parentheses at column 1 hold more than two items; nest them in pairs, like `((a b) c)`");
    /// ```
    pub fn parse(s: &str) -> Result<Tree, BracketError> {
        Tree::parse_bytes(s).map_err(|e| e.in_chars(s))
    }

    fn parse_bytes(s: &str) -> Result<Tree, BracketError> {
        let mut p = Parser { s: s.as_bytes(), at: 0, tree: Tree::empty(1), leaves: 0, groups: 0 };
        p.skip_ws();
        if p.at == p.s.len() {
            return Err(BracketError::Empty);
        }
        p.item()?;
        p.skip_ws();
        if p.at < p.s.len() {
            return Err(BracketError::Trailing { at: p.at });
        }
        p.tree.len = (p.leaves - 1) as u8;
        Ok(p.tree)
    }

    fn empty(operands: usize) -> Tree {
        Tree { splits: [0; MAX_OPERANDS - 1], len: (operands - 1) as u8 }
    }

    fn build(operands: usize, rule: impl Fn(usize) -> usize + Copy) -> Tree {
        check_operands(operands);
        let mut t = Tree::empty(operands);
        build(operands, rule, &mut t.splits, 0);
        t
    }
}

fn check_operands(operands: usize) {
    assert!(operands >= 1, "{}", BracketError::Empty);
    assert!(operands <= MAX_OPERANDS, "{}", BracketError::TooMany);
}

fn build(size: usize, rule: impl Fn(usize) -> usize + Copy, out: &mut [u8], pos: usize) -> usize {
    if size == 1 {
        return pos;
    }
    let k = rule(size);
    out[pos] = k as u8;
    let pos = build(k, rule, out, pos + 1);
    build(size - k, rule, out, pos)
}

fn validate(splits: &[usize], size: usize, pos: usize) -> Result<usize, BracketError> {
    if size == 1 {
        return Ok(pos);
    }
    let k = splits[pos];
    if k == 0 || k >= size {
        return Err(BracketError::BadSplit { index: pos, split: k, size });
    }
    let pos = validate(splits, k, pos + 1)?;
    validate(splits, size - k, pos)
}

const CATALAN: [u128; MAX_OPERANDS] = {
    let mut c = [1u128; MAX_OPERANDS];
    let mut i = 0;
    while i + 1 < MAX_OPERANDS {
        c[i + 1] = c[i] * 2 * (2 * i as u128 + 1) / (i as u128 + 2);
        i += 1;
    }
    c
};

fn unrank(size: usize, mut index: u128, out: &mut [u8], pos: usize) -> usize {
    if size == 1 {
        return pos;
    }
    for k in 1..size {
        let right = CATALAN[size - k - 1];
        let here = CATALAN[k - 1] * right;
        if index < here {
            out[pos] = k as u8;
            let pos = unrank(k, index / right, out, pos + 1);
            return unrank(size - k, index % right, out, pos);
        }
        index -= here;
    }
    unreachable!()
}

/// The iterator [`Tree::all`] returns.
#[derive(Clone, Debug)]
#[must_use = "iterators do nothing unless consumed"]
pub struct Trees {
    operands: usize,
    next: u128,
    end: u128,
}

impl Iterator for Trees {
    type Item = Tree;

    fn next(&mut self) -> Option<Tree> {
        if self.next >= self.end {
            return None;
        }
        let t = Tree::nth(self.operands, self.next);
        self.next += 1;
        t
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let left = self.end - self.next;
        match usize::try_from(left) {
            Ok(n) => (n, Some(n)),
            Err(_) => (usize::MAX, None),
        }
    }
}

impl core::iter::FusedIterator for Trees {}

impl ExactSizeIterator for Trees {}

struct Parser<'a> {
    s: &'a [u8],
    at: usize,
    tree: Tree,
    leaves: usize,
    groups: usize,
}

impl Parser<'_> {
    fn skip_ws(&mut self) {
        while self.at < self.s.len() && self.s[self.at].is_ascii_whitespace() {
            self.at += 1;
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.s.get(self.at).copied()
    }

    fn item(&mut self) -> Result<usize, BracketError> {
        match self.peek() {
            None => unreachable!(),
            Some(b')') => Err(BracketError::UnexpectedClose { at: self.at }),
            Some(b'(') => self.group(),
            Some(_) => self.atom(),
        }
    }

    fn atom(&mut self) -> Result<usize, BracketError> {
        while self.at < self.s.len() && !matches!(self.s[self.at], b'(' | b')') && !self.s[self.at].is_ascii_whitespace() {
            self.at += 1;
        }
        self.leaves += 1;
        if self.leaves > MAX_OPERANDS {
            unreachable!();
        }
        Ok(1)
    }

    fn group(&mut self) -> Result<usize, BracketError> {
        let open = self.at;
        self.at += 1;
        if self.groups == MAX_OPERANDS - 1 {
            return Err(BracketError::TooMany);
        }
        let slot = self.groups;
        self.groups += 1;
        match self.peek() {
            None => return Err(BracketError::Unclosed { at: open }),
            Some(b')') => return Err(BracketError::EmptyGroup { at: open }),
            _ => {}
        }
        let left = self.item()?;
        match self.peek() {
            None => return Err(BracketError::Unclosed { at: open }),
            Some(b')') => return Err(BracketError::SingleItem { at: open }),
            _ => {}
        }
        let right = self.item()?;
        match self.peek() {
            None => Err(BracketError::Unclosed { at: open }),
            Some(b')') => {
                self.at += 1;
                self.tree.splits[slot] = left as u8;
                Ok(left + right)
            }
            Some(_) => Err(BracketError::ExtraItem { at: open }),
        }
    }
}

impl fmt::Display for Tree {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let n = self.operands();
        let mut leaf = 0;
        let mut pos = 0;
        write_tree(f, &self.splits[..self.len as usize], n, n, &mut pos, &mut leaf)
    }
}

impl fmt::Debug for Tree {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Tree(\"{self}\")")
    }
}

fn write_tree(
    f: &mut fmt::Formatter<'_>,
    splits: &[u8],
    total: usize,
    size: usize,
    pos: &mut usize,
    leaf: &mut usize,
) -> fmt::Result {
    if size == 1 {
        let i = *leaf;
        *leaf += 1;
        return if total <= 26 {
            write!(f, "{}", (b'a' + i as u8) as char)
        } else {
            write!(f, "x{i}")
        };
    }
    let k = splits[*pos] as usize;
    *pos += 1;
    f.write_str("(")?;
    write_tree(f, splits, total, k, pos, leaf)?;
    f.write_str(" ")?;
    write_tree(f, splits, total, size - k, pos, leaf)?;
    f.write_str(")")
}

/// Why a bracketing could not be built or applied. `Display` says how to fix it.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
#[non_exhaustive]
pub enum BracketError {
    /// No values, or empty text.
    Empty,
    /// More than [`MAX_OPERANDS`] values in one [`Tree`].
    TooMany,
    /// A [`Tree`] was applied to a different number of values than it groups.
    Mismatch {
        /// How many values the tree groups.
        tree: usize,
        /// How many values were given.
        given: usize,
    },
    /// A split point in [`Tree::from_splits`] does not divide its group.
    BadSplit {
        /// Position in the split list.
        index: usize,
        /// The offending split.
        split: usize,
        /// The size of the group it was meant to divide.
        size: usize,
    },
    /// A `(` is never closed.
    Unclosed {
        /// Character position, from 0, of the `(`.
        at: usize,
    },
    /// A `)` with no `(` to close.
    UnexpectedClose {
        /// Character position, from 0, of the `)`.
        at: usize,
    },
    /// `()` with nothing inside.
    EmptyGroup {
        /// Character position, from 0, of the `(`.
        at: usize,
    },
    /// Parentheses around a single item.
    SingleItem {
        /// Character position, from 0, of the `(`.
        at: usize,
    },
    /// Parentheses around three or more items.
    ExtraItem {
        /// Character position, from 0, of the `(`.
        at: usize,
    },
    /// Text left over after the bracketing ended.
    Trailing {
        /// Character position, from 0, where the extra text starts.
        at: usize,
    },
}

impl BracketError {
    fn in_chars(self, s: &str) -> Self {
        let chars = |at: usize| s.get(..at).map_or(at, |head| head.chars().count());
        match self {
            BracketError::Unclosed { at } => BracketError::Unclosed { at: chars(at) },
            BracketError::UnexpectedClose { at } => BracketError::UnexpectedClose { at: chars(at) },
            BracketError::EmptyGroup { at } => BracketError::EmptyGroup { at: chars(at) },
            BracketError::SingleItem { at } => BracketError::SingleItem { at: chars(at) },
            BracketError::ExtraItem { at } => BracketError::ExtraItem { at: chars(at) },
            BracketError::Trailing { at } => BracketError::Trailing { at: chars(at) },
            other => other,
        }
    }
}

impl fmt::Display for BracketError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            BracketError::Empty => write!(
                f,
                "a bracketing needs at least one value; write one like `((a b) c)`"
            ),
            BracketError::TooMany => write!(
                f,
                "a `Tree` holds at most {MAX_OPERANDS} values; use `Bracketing::Left`, `Right` or `Balanced` for longer products"
            ),
            BracketError::Mismatch { tree, given } => write!(
                f,
                "the bracketing groups {tree} value{}, but {given} {} given",
                if tree == 1 { "" } else { "s" },
                if given == 1 { "was" } else { "were" }
            ),
            BracketError::BadSplit { index, split, size } => write!(
                f,
                "split {split} at index {index} cannot divide a group of {size} values; it must be between 1 and {}",
                size.saturating_sub(1)
            ),
            BracketError::Unclosed { at } => {
                write!(f, "the `(` at column {} is never closed", at.saturating_add(1))
            }
            BracketError::UnexpectedClose { at } => {
                write!(f, "unexpected `)` at column {}: there is no `(` for it to close", at.saturating_add(1))
            }
            BracketError::EmptyGroup { at } => write!(
                f,
                "the parentheses at column {} are empty; each pair must hold exactly two items, like `(a b)`",
                at.saturating_add(1)
            ),
            BracketError::SingleItem { at } => write!(
                f,
                "the parentheses at column {} hold one item; each pair must hold exactly two items, like `(a b)`",
                at.saturating_add(1)
            ),
            BracketError::ExtraItem { at } => write!(
                f,
                "the parentheses at column {} hold more than two items; nest them in pairs, like `((a b) c)`",
                at.saturating_add(1)
            ),
            BracketError::Trailing { at } => write!(
                f,
                "unexpected text at column {} after the bracketing ended; wrap everything in one outer pair, like `((a b) c)`",
                at.saturating_add(1)
            ),
        }
    }
}

impl core::error::Error for BracketError {}

/// Products of a slice of values with an explicit grouping.
///
/// Implemented for `[A]`, so it works on arrays, slices and `Vec`s.
pub trait Products<A> {
    /// The product grouped as `bracketing` says. An empty slice gives `1`.
    ///
    /// Fails only when a [`Tree`] groups a different number of values than the slice holds.
    fn product_with(&self, bracketing: impl Into<Bracketing>) -> Result<A, BracketError>;

    /// The product, for algebras where grouping cannot matter. An empty slice gives `1`.
    ///
    /// On octonions this does not compile; use
    /// [`product_with`](Products::product_with), or an [`artin`](crate::artin) scope.
    #[must_use]
    fn product(&self) -> A
    where
        A: Associative;
}

impl<A: Algebra> Products<A> for [A] {
    fn product_with(&self, bracketing: impl Into<Bracketing>) -> Result<A, BracketError> {
        let xs = self;
        Ok(match bracketing.into() {
            Bracketing::Left => left(xs),
            Bracketing::Right => xs.iter().rev().copied().reduce(|acc, x| x * acc).unwrap_or(A::one()),
            Bracketing::Balanced => {
                if xs.is_empty() {
                    A::one()
                } else {
                    balanced(xs)
                }
            }
            Bracketing::Tree(t) => {
                if t.operands() != xs.len() {
                    return Err(BracketError::Mismatch { tree: t.operands(), given: xs.len() });
                }
                eval(xs, &t.splits[..t.len as usize]).0
            }
        })
    }


    fn product(&self) -> A
    where
        A: Associative,
    {
        left(self)
    }
}

fn left<A: Algebra>(xs: &[A]) -> A {
    xs.iter().copied().reduce(|acc, x| acc * x).unwrap_or(A::one())
}

fn balanced<A: Algebra>(xs: &[A]) -> A {
    if xs.len() == 1 {
        return xs[0];
    }
    let (l, r) = xs.split_at(xs.len() / 2);
    balanced(l) * balanced(r)
}

fn eval<'s, A: Algebra>(xs: &[A], splits: &'s [u8]) -> (A, &'s [u8]) {
    if xs.len() == 1 {
        return (xs[0], splits);
    }
    let k = splits[0] as usize;
    let (l, rest) = eval(&xs[..k], &splits[1..]);
    let (r, rest) = eval(&xs[k..], rest);
    (l * r, rest)
}
