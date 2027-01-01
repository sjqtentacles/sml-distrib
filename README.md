# sml-distrib

[![CI](https://github.com/sjqtentacles/sml-distrib/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-distrib/actions/workflows/ci.yml)

Probability distributions for Standard ML — pdf, cdf, and pure functional
sampling via **sml-prng** (SplitMix64). All sampling threads generator state
explicitly so computations are deterministic and reproducible.

Seventeen distributions, each with `pdf`, `logPdf`, `cdf`, `sf` (survival
function), `quantile`, `sample`, `sampleN`, the first four moments, `entropy`,
`mode` and `support`, behind two shared signatures, `CONTINUOUS` and
`DISCRETE`.

## Supported distributions

| Distribution | Parameters | Support |
|---|---|---|
| `Normal` | `mu`, `sigma` | ℝ |
| `Gamma` | `shape`, `scale` | (0, ∞) |
| `Beta` | `alpha`, `beta` | (0, 1) |
| `Poisson` | `lambda` | ℕ |
| `Binomial` | `n`, `p` | {0..n} |
| `Uniform` | `lo`, `hi` | [lo, hi] |
| `Exponential` | `rate` | [0, ∞) |
| `LogNormal` | `mu`, `sigma` | (0, ∞) |
| `ChiSquare` | `df` | (0, ∞) |
| `StudentT` | `df` | ℝ |
| `FDist` | `d1`, `d2` | (0, ∞) |
| `Bernoulli` | `p` | {0, 1} |
| `Geometric` | `p` (failures before the first success) | ℕ |
| `NegBinomial` | `r`, `p` (failures before the `r`-th success, `r` real) | ℕ |
| `Hypergeometric` | `total`, `successes`, `draws` | {max(0, draws+successes−total)..min(draws, successes)} |
| `DiscreteUniform` | `lo`, `hi` | {lo..hi} |
| `Categorical` | a `real vector` of weights | {0..length−1} |

`Normal`, `Gamma`, `Beta` and `Uniform` through `FDist` match `CONTINUOUS`
(functions of a `real`); `Poisson`, `Binomial` and `Bernoulli` through
`Categorical` match `DISCRETE` (functions of an `int`, `pdf` being the
probability mass function).

## API sketch

```sml
(* Continuous: Normal *)
val p = Distrib.Normal.pdf {mu=0.0, sigma=1.0} 0.0     (* ~0.3989 *)
val c = Distrib.Normal.cdf {mu=0.0, sigma=1.0} 1.96    (* ~0.975 *)
val (x, rng') = Distrib.Normal.sample {mu=0.0, sigma=1.0} rng

(* Discrete: Poisson *)
val p = Distrib.Poisson.pdf {lambda=3.0} 2   (* P(X=2) = e^-3 * 3^2 / 2! *)
val (k, rng') = Distrib.Poisson.sample {lambda=3.0} rng

(* Tails and logs that do not cancel or underflow *)
val s  = Distrib.Normal.sf {mu=0.0, sigma=1.0} 9.0       (* 1.1286e-19; 1 - cdf is 0 *)
val lp = Distrib.Normal.logPdf {mu=0.0, sigma=1.0} 40.0  (* ~-800.92; pdf is 0 *)

(* Quantiles: the inverse of cdf; for integers the smallest k with cdf k >= q *)
val z = Distrib.Normal.quantile {mu=0.0, sigma=1.0} 0.975    (* 1.959964 *)
val t = Distrib.StudentT.quantile {df=10.0} 0.975            (* 2.228139 *)
val k = Distrib.Poisson.quantile {lambda=4.0} 0.99           (* 9 *)

(* Moments, entropy, mode, support *)
val m = Distrib.Gamma.mean {shape=2.0, scale=2.0}            (* 4.0 *)
val h = Distrib.Gamma.entropy {shape=2.0, scale=2.0}         (* 2.270363 nats *)
val (lo, hi) = Distrib.Binomial.support {n=10, p=0.5}        (* (0, SOME 10) *)

(* Many draws at once: the same stream as repeated `sample` *)
val (xs, rng') = Distrib.Exponential.sampleN {rate=4.0} 1000 rng

(* Binomial in O(1) uniforms per draw instead of n *)
val (k, rng') = Distrib.Binomial.sampleFast {n=1000000, p=0.5} rng

(* Categorical: build the alias table once, then O(1) per draw *)
val table = Distrib.Categorical.prepare (Vector.fromList [1.0, 2.0, 3.0, 4.0])
val (i, rng') = Distrib.Categorical.sampleWith table rng
```

Each structure matches one of two signatures from `distrib.sig`, so generic
code can take any distribution as a functor argument:

```sml
functor Describe (C : CONTINUOUS) =
struct
  fun median (p : C.param) = C.quantile p 0.5
end
structure G = Describe (Distrib.Gamma)
```

| Function | `CONTINUOUS` | `DISCRETE` |
|---|---|---|
| `pdf`, `logPdf`, `cdf`, `sf` | `param -> real -> real` | `param -> int -> real` |
| `quantile` | `param -> real -> real` | `param -> real -> int` |
| `sample` | `param -> rng -> real * rng` | `param -> rng -> int * rng` |
| `sampleN` | `param -> int -> rng -> real list * rng` | `param -> int -> rng -> int list * rng` |
| `mean`, `variance`, `skewness`, `kurtosis`, `entropy` | `param -> real` | `param -> real` |
| `mode` | `param -> real` | `param -> int` |
| `support` | `param -> real * real` | `param -> int * int option` |

`kurtosis` is the excess kurtosis. A moment that is infinite is `+inf`; one
that does not exist (or the skewness of a point mass) is NaN. So
`FDist.skewness` is `+inf` for 4 < `d2` <= 6 and NaN for `d2` <= 4, where the
variance is infinite too. `entropy` is in
nats. `support` of an unbounded integer distribution has `NONE` as its upper
end. Extras: `Binomial.sampleFast`/`sampleFastN`, and `Categorical.prepare`,
`sampleWith`, `sampleWithN` over an abstract `Categorical.table`.

### Other generators

`Distrib` is `DistribFn (SplitMix64)`. The functor takes any sml-prng
generator matching `RANDOM`:

```sml
structure DistribX = DistribFn (Xoshiro256ss)
val (x, s') = DistribX.Normal.sample {mu=0.0, sigma=1.0} (Xoshiro256ss.seed 0w42)
```

The test suite runs every sampler check through `Xoshiro256ss` as well.

### Conventions

- `pdf` is 0 outside the support and, for `Gamma`, `Beta`, `ChiSquare`,
  `FDist` and `LogNormal`, also at the ends of it, even where the density's
  limit there is not 0 (`Gamma.pdf {shape=1.0, scale=1.0} 0.0` is 0).
  `Exponential` and `Uniform` have closed supports: `Exponential.pdf p 0.0` is
  the rate. `logPdf` is `~inf` wherever `pdf` is 0.
- `quantile p 0.0` and `quantile p 1.0` are the ends of the support (infinite
  where it is); on an integer distribution with no upper end `quantile p 1.0`
  raises `Domain`. For an integer distribution and `q` above 1/2 the smallest
  `k` is decided by `sf k <= 1 - q`, which stays exact where the rounded `cdf`
  is already 1. Integer results are kept within 32 bits on every compiler:
  a quantile or mode above `2^31 - 1` raises `Domain`.
- `support` is where the mass is: `(0, SOME 0)` for `Binomial` with `p = 0` or
  `Poisson` with `lambda = 0`, and without the zero weights at either end of a
  `Categorical`.
- `Beta.mode` is NaN when both parameters are below 1 (two modes); `Uniform`
  and `DiscreteUniform` report the midpoint and the lower end.
- `Categorical` takes non-negative weights that need not sum to 1. Every
  function given the weights costs O(length); use `prepare` for repeated draws.

### Sampling methods

| Distribution | Method | Uniforms per draw |
|---|---|---|
| `Normal`, `LogNormal` | Box–Muller (one of the pair) | 2 |
| `Gamma`, `ChiSquare` | Marsaglia–Tsang; for shape < 1 the boost `U^(1/shape)` | 3 per attempt, +1 for shape < 1 |
| `Beta`, `FDist` | two Gamma draws | as two Gamma draws |
| `StudentT` | a normal over the root of a Gamma draw | 2 + a Gamma draw |
| `Uniform`, `Exponential`, `Bernoulli`, `Geometric` | inversion | 1 |
| `Poisson` | product of uniforms below 500, Hörmann's PTRS from 500 | about `lambda + 1`; 2 per attempt |
| `Binomial.sample` | `n` Bernoulli trials | `n` |
| `Binomial.sampleFast` | inversion if `n min(p, 1-p) < 10`, else Hörmann's BTRS | 1; 2 per attempt |
| `NegBinomial` | Poisson with a Gamma-distributed mean | a Gamma draw + a Poisson draw |
| `Hypergeometric` | deals the items one by one | `min (draws, total - draws)` |
| `DiscreteUniform` | sml-prng's unbiased `intRange` | as `intRange` |
| `Categorical` | Walker/Vose alias table | `intRange` + 1 |

## Known limitations

- Accuracy, measured against mpmath (relative errors). `sf`, `logPdf`,
  `quantile`, moments and `entropy` of every distribution, and `pdf` and `cdf`
  of all but `Normal`, `Gamma`, `Beta`, `Poisson` and `Binomial`, are good to
  about 1e-14 in the body of the distribution and 2e-12 at worst in tails down
  to 1e-300, for shapes, degrees of freedom, counts and rates from 1e-16 to
  1e4. Above that the error grows, to about 1e-10 at 2e9. Where the cdf is
  steep in units of the spacing of the reals (for example `Beta` with a
  parameter below 1, near 1) `quantile` gives the nearest representable
  number, and `cdf` of it can differ from `q` by more.
- `pdf` and `cdf` of `Normal`, `Gamma`, `Beta`, `Poisson` and `Binomial` keep
  their original kernels, so that their results do not change: about 1e-11 at
  ordinary parameters, 1e-9 near 1e5. `Gamma.cdf` and `Beta.cdf` lose digits as
  a shape falls (an error near 1e-16 / shape), and stop converging above a
  shape of about 2.5e9; `1 - sf` is the better value there.
- `quantile` raises `Domain` for `Gamma` shape, `Beta` alpha or beta,
  `NegBinomial` r or `Poisson` lambda above 2e9, and for `ChiSquare`,
  `StudentT` or `FDist` degrees of freedom above 4e9. `sf` and `logPdf` still
  work above that: with beta shapes up to 1e15 the error of `sf` was 3e-9 at
  5 standard deviations and 7e-8 at 35.
- `Gamma` sampling uses the Marsaglia–Tsang method; shape < 1 is handled via
  the boost trick but may be slightly slower.
- No multivariate distributions (MVN, Dirichlet) — out of scope for this library.
- All functions raise `Distrib.Domain` on invalid parameters: NaN or infinite
  parameters, `sigma`, `shape`, `scale`, `alpha`, `beta`, `rate`, `df`, `d1`,
  `d2` or `r` `<= 0`, `lambda < 0`, `n < 0`, `p` outside `[0, 1]` (outside
  `(0, 1]` for `Geometric` and `NegBinomial`), `lo >= hi` for `Uniform`,
  `lo > hi` for `DiscreteUniform`, inconsistent `Hypergeometric` counts, and
  `Categorical` weights that are empty, negative, not finite or all zero.
  `quantile` also raises it for `q` outside `[0, 1]`, and `sampleN` for a
  negative count.
- `Poisson.sample` multiplies uniforms for `lambda < 500` and uses Hörmann's
  PTRS transformed rejection from 500 up. Above `2e9` it raises `Domain`, since
  a draw might not fit a 32-bit `int`. For the same reason `Geometric.sample`
  raises `Domain` for `p < 2e-8`, and `NegBinomial.sample` when its internal
  Poisson mean exceeds `2e9`.
- `Hypergeometric.cdf`, `sf`, `quantile` and `sample` take time proportional
  to the size of the support (or the number of draws); `Binomial.sample` takes
  `n` uniforms (use `sampleFast`).
- `entropy` of `Binomial`, `NegBinomial` and `Hypergeometric` is summed over
  the mass function when that has up to 4000 relevant terms, integrated by
  Gauss-Legendre quadrature with an Euler-Maclaurin correction when it has
  more, and `ln (2 pi e var) / 2 - skewness^2 / 12` from a variance of 1e8
  (`NegBinomial`: from `r (1 - p)` = 1e8). `Poisson.entropy` switches to its
  asymptotic series above `lambda = 1000`. `NegBinomial.entropy` raises
  `Domain` for `p < 1e-300` with `r < 1`.
- `DiscreteUniform` works in reals, so `cdf` and `quantile` are exact only
  while `hi - lo` is below 2^53 (always, with 32-bit ints).
- Printing: MLton and Poly/ML format a negative zero differently (`0.0` and
  `~0.0`), so a result that echoes a `~0.0` parameter prints differently;
  no other difference between the two compilers turned up in the tests or in
  120,000 further calls with random and hostile arguments.

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-distrib
smlpkg sync
```

Reference from your `.mlb`:

```
lib/github.com/sjqtentacles/sml-distrib/distrib.mlb
```

## Example

`make example` builds and runs [`examples/demo.sml`](examples/demo.sml), which
evaluates pdf/cdf and draws pure samples from Normal, Gamma, and Poisson
distributions, then shows tails, quantiles, moments, the discrete
distributions and bulk sampling, threading sml-prng SplitMix64 generators
seeded from literal constants (output is byte-identical under MLton and
Poly/ML):

```
Normal(mu=0, sigma=1):
  pdf 0.0  = 0.398942
  pdf 1.0  = 0.241971
  cdf 1.96 = 0.975002
  sample 1 = ~0.734017
  sample 2 = ~0.722696

Gamma(shape=2, scale=2):
  pdf 3.0  = 0.167348
  cdf 3.0  = 0.442175
  sample 1 = 16.019550

Poisson(lambda=4):
  pdf 4    = 0.195367
  cdf 4    = 0.628837
  sample 1 = 4
  sample 2 = 3

Tails and quantiles:
  1 - Normal cdf 9.0          = 0.0000E0
  Normal sf 9.0               = 1.1286E~19
  Normal logPdf 40.0          = ~800.918939
  Normal quantile 0.975       = 1.959964
  StudentT(10) quantile 0.975 = 2.228139
  ChiSquare(3) quantile 0.95  = 7.814728
  FDist(3,20) sf 3.0          = 0.054859
  Gamma(2,2) quantile 0.5     = 3.356694
  Beta(2,5) quantile 0.9      = 0.510316

Moments:
  Gamma(2,2): mean 4.000000, variance 8.000000, median 3.356694, entropy 2.270363
  LogNormal(0,0.5): mean 1.133148, variance 0.364696, median 1.000000, entropy 0.725791
  Exponential(4): mean 0.250000, variance 0.062500, median 0.173287, entropy ~0.386294
  Uniform(-1,3): mean 1.000000, variance 1.333333, median 1.000000, entropy 1.386294
  Gamma(2,2) skewness 1.414214, excess kurtosis 3.000000, mode 2.000000

Discrete:
  Hypergeometric(52,13,5) pdf 2    = 0.274280
  Hypergeometric(52,13,5) sf 2     = 0.092767
  NegBinomial(3,0.25) cdf 5        = 0.321457
  NegBinomial(3,0.25) quantile 0.9 = 17
  Geometric(0.2) mean              = 4.000000
  Poisson(4) quantile 0.99         = 9
  Poisson(4) entropy               = 2.086673

Sampling:
  ten dice                  = 6 2 5 2 3 5 3 1 1 4
  Binomial(1e6,0.5) x 3     = 499803 499442 498729
  Categorical(1,2,3,4) x 12 = 0 2 3 3 3 2 2 3 3 3 3 3
  StudentT(5) x 3           = ~0.905934 ~0.415327 0.513791
```

## Building and testing

```sh
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make clean
```

## Project layout

```
sml.pkg
Makefile
lib/github.com/sjqtentacles/sml-distrib/
  distrib.sig     CONTINUOUS, DISCRETE and DISTRIB signatures
  distrib.sml     implementation: functor DistribFn, structure Distrib
  distrib.mlb
test/
  test.sml        pdf/cdf/sample assertion suite
  test_ext.sml    reference tables, quantiles, moments, samplers and domain
                  checks for the rest of the API, also run through Xoshiro256ss
```

## License

MIT. See [LICENSE](LICENSE).
