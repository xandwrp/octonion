# Float range in norm, inv, division

## The problem

`norm_sqr` is a plain sum of squares. For `f64` it overflows to `inf` once a coordinate passes about `1.3e154` and underflows to `0` below about `1.5e-154`. For `f32` those limits are about `1.8e19` and `1e-19`. Anything built directly on it (`norm`, `normalize`, `inv`, `a / b`, `ln`, `exp`, `powf`) returned `0`, `inf`, `None` or NaN for roughly half of all representable octonions.

## The fix

`Field::rescale(norm_sqr)` (hidden, in `src/scalar.rs`) returns an exact power of two when `norm_sqr` is outside `[SAFE, 1/SAFE]`, where `SAFE = MIN_POSITIVE / EPSILON`:

| Type | Scale up | Scale down |
|---|---|---|
| `f64` | `2^600` | `2^-600` |
| `f32` | `2^100` | `2^-100` |

One rescale always lands `norm_sqr` back inside `[SAFE, 1/SAFE]`, even for 16 coordinates and subnormal inputs. `rescaled(a)` in `src/algebra.rs` returns `(a * k, norm_sqr(a * k), k)`, and every float-sensitive method works on the scaled value. Exact fields (user rationals) keep the default `None` and are untouched.

## The trap

In `a / b` both operands are rescaled, and the result has to be multiplied by `kb / ka`. If `ka == kb`, applying them one after the other (`.scale(kb).scale(1 / ka)`) sends the intermediate through the subnormal range or to `inf`, and you lose the answer. Skip both when they are equal. When they differ they always push in the same direction, or one is `1`, so applying them in turn is safe.

## How to check

`tests/numerics.rs` pins the edge cases. For a broad sweep, generate 200k random octonions with coordinates of magnitude `10^[-300, 300]`, compare `norm()` against `m * sqrt(sum((c / m)^2))` with `m = max |c|`, and check `x * x.inv() ≈ 1` and `|x / y| ≈ |x| / |y|`. After the fix: 0 failures, worst relative error in `norm` 4.4e-16.
