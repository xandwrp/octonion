# Coverage

Source-based coverage with rustc's `-C instrument-coverage`. Nothing to install: Arch's `llvm` package ships `llvm-profdata` and `llvm-cov`. They only read the profiles if their LLVM major version matches rustc's, so compare `rustc -vV | grep LLVM` with `llvm-profdata --version` first. Both were 23.1.5 when this was written.

## Run it

Use a separate target dir so the instrumented build doesn't clobber the normal one, and put it somewhere that isn't `/tmp`:

```sh
S=$PWD/../octonion-cov   # anywhere outside the repo
export CARGO_TARGET_DIR=$S/target RUSTFLAGS="-C instrument-coverage" LLVM_PROFILE_FILE="$S/prof/%p-%m.profraw"
cargo test --all-features --tests
cargo test --no-default-features --features libm,e8 --tests
llvm-profdata merge -sparse $S/prof/*.profraw -o $S/m.profdata
BINS=($(find $S/target/debug/build/octonion -type f -perm -u+x ! -name '*.d' ! -name '*.rlib'))
A=(); for b in $BINS; do A+=(-object $b); done
llvm-cov report "${A[@]:1}" -instr-profile=$S/m.profdata -ignore-filename-regex='(\.cargo|rustc|/tests/)'
```

Swap `report` for `show -show-instantiations=false` to see the code line by line. A `0|` in the count column means the line never ran; `^0` under a line marks a region inside it that never ran.

Both feature runs matter. Under `libm` the `Real` impls in `scalar.rs` are a different set of functions from the `std` ones.

## Traps

- cargo 1.100 puts test binaries in `target/debug/build/octonion/<hash>/…`, not `target/debug/deps`. Old recipes that glob `deps/` find nothing.
- Doctests are not counted. That needs nightly (`-Z unstable-options --persist-doctests`). Code reached only through doctests shows as missed.
- Generic code is only covered for the instantiations the tests use. 100% on a generic function doesn't mean every scalar was tried.

## Known misses that are fine

As of 0.2.0: 97.2% of lines, 94.2% of regions. What's left is expected:

- `e8.rs` `code()`: a `const fn` evaluated at compile time, so it never runs in a test binary.
- `bracket.rs`: the `unreachable!()`s in `unrank`, `item` (top-level `parse` rejects empty input, and `group` peeks before every `item`) and `atom` (63 groups at most, and a tree whose nodes have at most two children has at most one more leaf than nodes, so at most 64 leaves); `size_hint`'s overflow arm.
- `algebra.rs` default `im` and `scalar.rs` default `Field::rescale`: every in-crate type overrides them.
- `^0` on `?` after `fmt::Write` calls: the error arm only fires when the writer fails.

## What it has caught

- `Display` with a precision wide enough to overflow the 64-byte coefficient buffer (around `{:.62}` and up) printed terms that round to zero, such as `0.000…e₁`. The fallback path had zero hits. Pinned by `display_long_coefficients` in `tests/ops.rs`.
