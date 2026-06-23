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
- All functions raise `Distrib.Domain` on invalid parameters (e.g. `sigma <= 0`).

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-distrib
smlpkg sync
```

Reference from your `.mlb`:

```
lib/github.com/sjqtentacles/sml-distrib/distrib.mlb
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
