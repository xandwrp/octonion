use core::marker::PhantomData;

mod sealed {
    pub trait Sealed {}
}

use crate::algebra::{Alternative, Associative, Commutative, Composition, Coords, PowerAssociative};

/// A type built by Cayley–Dickson doubling, tagged with how many doublings deep it is.
///
/// The [`Level`] decides which law traits the type gets, so the compiler can
/// say "Octonions are not associative" rather than naming a nested `CD`.
pub trait CayleyDickson: Coords {
    /// How many doublings: [`Reals`], [`Complexes`], [`Quaternions`], ...
    type Level: Level;
}

/// A step on the Cayley–Dickson ladder. Sealed: the steps are the ones listed here.
pub trait Level: sealed::Sealed {
    /// The step one doubling up.
    type Next: Level;
}

/// Level 0: the scalars themselves.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Reals;
/// Level 1: 2 coordinates.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Complexes;
/// Level 2: 4 coordinates.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Quaternions;
/// Level 3: 8 coordinates.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Octonions;
/// Level 4: 16 coordinates.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Sedenions;
/// Level 5 and up: 32 coordinates and more. Only power-associativity survives.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default, Debug)]
pub struct Beyond<L>(PhantomData<L>);

impl sealed::Sealed for Reals {}
impl sealed::Sealed for Complexes {}
impl sealed::Sealed for Quaternions {}
impl sealed::Sealed for Octonions {}
impl sealed::Sealed for Sedenions {}
impl<L: Level> sealed::Sealed for Beyond<L> {}

impl Level for Reals {
    type Next = Complexes;
}

impl Level for Complexes {
    type Next = Quaternions;
}

impl Level for Quaternions {
    type Next = Octonions;
}

impl Level for Octonions {
    type Next = Sedenions;
}

impl Level for Sedenions {
    type Next = Beyond<Sedenions>;
}

impl<L: Level> Level for Beyond<L> {
    type Next = Beyond<Self>;
}

/// Levels whose algebras are [`Commutative`](crate::Commutative).
#[diagnostic::on_unimplemented(
    message = "{Self} are not commutative: `a * b` and `b * a` can give different results",
    label = "this needs `a * b == b * a`, which {Self} do not guarantee",
    note = "only reals and complex numbers commute; `a.commutator(b)` measures the difference"
)]
pub trait CommutativeLevel: Level {}

/// Levels whose algebras are [`PowerAssociative`](crate::PowerAssociative).
#[diagnostic::on_unimplemented(
    message = "{Self} are not power-associative",
    label = "this needs powers of one value to be independent of grouping"
)]
pub trait PowerAssociativeLevel: Level {}

/// Levels whose algebras are [`Alternative`](crate::Alternative).
#[diagnostic::on_unimplemented(
    message = "{Self} are not alternative: even `(a * a) * b` and `a * (a * b)` can give different results",
    label = "this needs products of two values to ignore grouping, which {Self} do not guarantee",
    note = "only powers of a single value are safe to regroup here; `pow`-style code is fine, two-value code is not"
)]
pub trait AlternativeLevel: PowerAssociativeLevel {}

/// Levels whose algebras are [`Associative`](crate::Associative).
#[diagnostic::on_unimplemented(
    message = "{Self} are not associative: `(a * b) * c` and `a * (b * c)` can give different results",
    label = "this needs any grouping to give the same result, which {Self} do not guarantee",
    note = "choose the grouping yourself with `xs.product_with(Bracketing::Left)`, `Bracketing::Right`, `Bracketing::Balanced` or a `Tree`",
    note = "or work inside `artin(a, b, |x, y| ...)`: anything built from just two values associates there"
)]
pub trait AssociativeLevel: AlternativeLevel {}

/// Levels whose algebras are [`Composition`](crate::Composition) algebras.
#[diagnostic::on_unimplemented(
    message = "{Self} do not preserve the norm: `|a * b|` can differ from `|a| * |b|`, and nonzero values can multiply to zero",
    label = "this needs a multiplicative norm, which {Self} do not have",
    note = "the norm is multiplicative, and inverses exist, only up to octonions"
)]
pub trait CompositionLevel: Level {}

impl PowerAssociativeLevel for Reals {}
impl PowerAssociativeLevel for Complexes {}
impl PowerAssociativeLevel for Quaternions {}
impl PowerAssociativeLevel for Octonions {}
impl PowerAssociativeLevel for Sedenions {}
impl<L: Level> PowerAssociativeLevel for Beyond<L> {}

impl AlternativeLevel for Reals {}
impl AlternativeLevel for Complexes {}
impl AlternativeLevel for Quaternions {}
impl AlternativeLevel for Octonions {}

impl AssociativeLevel for Reals {}
impl AssociativeLevel for Complexes {}
impl AssociativeLevel for Quaternions {}

impl CommutativeLevel for Reals {}
impl CommutativeLevel for Complexes {}

impl CompositionLevel for Reals {}
impl CompositionLevel for Complexes {}
impl CompositionLevel for Quaternions {}
impl CompositionLevel for Octonions {}

impl<A> PowerAssociative for A
where
    A: CayleyDickson,
    A::Level: PowerAssociativeLevel,
{
}

impl<A> Alternative for A
where
    A: CayleyDickson,
    A::Level: AlternativeLevel,
{
}

impl<A> Associative for A
where
    A: CayleyDickson,
    A::Level: AssociativeLevel,
{
}

impl<A> Commutative for A
where
    A: CayleyDickson,
    A::Level: CommutativeLevel,
{
}

impl<A> Composition for A
where
    A: CayleyDickson,
    A::Level: CompositionLevel,
{
}
