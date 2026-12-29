# sml-distrib

[![CI](https://github.com/sjqtentacles/sml-distrib/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-distrib/actions/workflows/ci.yml)

Probability distributions for Standard ML — pdf, cdf, and pure functional
sampling via **sml-prng** (SplitMix64). All sampling threads generator state
explicitly so computations are deterministic and reproducible.

## Supported distributions

| Distribution | Parameters | Support |
|---|---|---|
| `Normal` | `mu`, `sigma` | ℝ |
| `Gamma` | `shape`, `scale` | (0, ∞) |
| `Beta` | `alpha`, `beta` | (0, 1) |
| `Poisson` | `lambda` | ℕ |
| `Binomial` | `n`, `p` | {0..n} |

## API sketch

```sml
(* Continuous: Normal *)
val p = Distrib.Normal.pdf {mu=0.0, sigma=1.0} 0.0     (* ~0.3989 *)
val c = Distrib.Normal.cdf {mu=0.0, sigma=1.0} 1.96    (* ~0.975 *)
val (x, rng') = Distrib.Normal.sample {mu=0.0, sigma=1.0} rng

(* Discrete: Poisson *)
val p = Distrib.Poisson.pdf {lambda=3.0} 2   (* P(X=2) = e^-3 * 3^2 / 2! *)
val (k, rng') = Distrib.Poisson.sample {lambda=3.0} rng
```

## Known limitations

- `Beta.cdf` uses a numerical incomplete-beta approximation; accuracy degrades
  for extreme parameters (alpha or beta < 0.1 or > 100).
- `Gamma` sampling uses the Marsaglia–Tsang method; shape < 1 is handled via
  the boost trick but may be slightly slower.
- No multivariate distributions (MVN, Dirichlet) — out of scope for this library.
- All functions raise `Distrib.Domain` on invalid parameters: NaN or infinite
  parameters, `sigma`, `shape`, `scale`, `alpha` or `beta` `<= 0`, `lambda < 0`,
  `n < 0`, and `p` outside `[0, 1]`.
- `Poisson.sample` multiplies uniforms for `lambda < 500` and uses Hörmann's
  PTRS transformed rejection from 500 up. Above `2e9` it raises `Domain`, since
  a draw might not fit a 32-bit `int`.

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
distributions, threading an sml-prng SplitMix64 generator seeded from a
literal constant (output is byte-identical under MLton and Poly/ML):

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
  distrib.sig     DISTRIB signature (Normal, Gamma, Beta, Poisson, Binomial)
  distrib.sml     implementation
  distrib.mlb
test/
  test.sml        pdf/cdf/sample assertion suite
```

## License

MIT. See [LICENSE](LICENSE).
