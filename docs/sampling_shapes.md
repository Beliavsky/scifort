# Univariate sampling interfaces and array contracts

All 130 native univariate families (109 continuous and 21 discrete) have bulk
C and Python sampling interfaces. They call the existing public array samplers
in [random_variates.f90](../src/random_variates.f90). No sampling algorithm,
quantile approximation or numerical domain has been changed.

For broadcast parameters and multidimensional outputs, see
[Shaped sampling](sampling_nd_c_api.md). Existing vector methods remain unchanged.

## Python

```python
state = api.rng(12345)
x = api.sampling.normal(state, 100, loc=2.0, scale=3.0)
k = api.sampling.binomial(state, 100, n=10, p=0.4)
y = api.sampling.poisson_binom(state, 100, p=[0.2, 0.4, 0.7])
saved = state.state
out = np.empty(10, dtype=np.float64)
api.sampling.gamma(state, 10, a=2.0, out=out)
state.set_state(saved)  # replay the next draws
```

Methods return a binary64 vector of length `size`, including discrete samples.
Use `size=1` and select the first element for a single draw.
`size` is an integer in `[0, INT_MAX]`; booleans are rejected. Shape parameters
are keyword-only and required. `loc` defaults to zero and `scale` to one.
An optional `out` must be a writable, aligned, contiguous, native-endian float64
vector of exactly that length, disjoint from state and parameter storage.
Input probability vectors may be read-only or strided and are copied if needed.
Invalid storage, size, rank or library ownership raises before advancing state.
Invalid numerical parameters retain the native NaN results and state behavior.

`api.sampling.uniform(state, size, loc=..., scale=...)` samples a distribution;
the existing raw stream method `state.uniform(size, out=...)` remains available.
The low-level `api.sampling_bridge.<family>(state, ..., n_samples=size)` returns
`ArrayResult(status, outputs)` and accepts `out={'samples': buffer}`. Its
parameter names follow the C column below.

## C and explicit shape Fortran

Include [scifort.h](../include/scifort.h); generated declarations are in
[scifort_generated_sampling.h](../include/scifort_generated_sampling.h).
Symbols are `scifort_<family>_rvs_array_f64`. Most signatures are:

```c
void scifort_normal_rvs_array_f64(int n_samples, int64_t state[6],
    double samples[n_samples], double loc, double scale, int *status);
```

The actual portable C/C++ header declares array buffers as pointers. Probability
vector sampling adds independent `n_prob` after `n_samples`:

```c
void scifort_poisson_binom_rvs_array_f64(int n_samples, int n_prob,
    int64_t state[6], double *samples, const double *p, double loc, int *status);
```

All shape parameters, including integer-valued discrete parameters, are
binary64. Supply `loc`/`scale` explicitly at this boundary. All pointers must
be valid, aligned, correctly sized and disjoint; even zero-length calls require
valid dummy storage. Zero lengths are accepted; negative lengths return status
1 before access. Invalid serialized RNG state returns status 4. Both errors
preserve state and samples. A completed native call returns status 0, retaining
any native NaN/infinity; status 0 does not certify valid numerical parameters.

The caller owns the int64 recurrence components described by
[scifort_rng.h](../include/scifort_rng.h). Seed through `scifort_rng_seed_i64`
or serialize an existing native state. Empty calls validate serialized state
and consume no draws. Never concurrently mutate the same state object.

Generated [Fortran wrappers](../src/c_api/generated/sampling_generated.f90)
use explicit shapes and reconstruct native state locally. The reviewed
[bridge](../src/c_api/sampling_bridge.f90) calls the assumed-shape native API.
Its [generated shape contracts](sampling_bridge_shapes.md) are checked against
the native declarations. All native `samples(:)` declarations now document
their output length; the Poisson-binomial `p(:)` length is independent.

## Reproducibility and numerical limits

Samples and final RNG state match the native array procedures for the same
input state and parameters. Splitting a batch preserves the stream. Most
families use inverse quantiles, with one native uniform draw per sample.
Poisson-binomial sampling consumes one uniform for each Bernoulli trial per
sample, including probabilities zero and one; an empty probability vector is
invalid, produces NaN for each requested sample and consumes no draws.
Wallenius sampling consumes draws
sequentially while both object types remain; deterministic steps consume none.
Do not infer state advancement from sample count alone.

Existing quantile range, tail, parameter and performance limitations apply;
this interface does not imply full-domain numerical coverage. Specialized
inverse quantiles can be expensive. Streams differ from NumPy/SciPy RNG streams
even with the same seed. Existing numerical implementations and their
[provenance](../CODE_PROVENANCE.md) are unchanged.

## Families and parameter order

The table lists parameters after `state, samples` in Fortran/C (after extent
arguments in C), and after `state, size` in Python. Native argument declarations
in [random_variates.f90](../src/random_variates.f90) give meanings and domains.
The C bridge spells the Python keyword `lambda` as `lambda_`.

| Family | C/bridge parameters | Python parameters |
| --- | --- | --- |
| `normal` | `loc, scale` | `loc, scale` |
| `uniform` | `loc, scale` | `loc, scale` |
| `exponential` | `loc, scale` | `loc, scale` |
| `laplace` | `loc, scale` | `loc, scale` |
| `logistic` | `loc, scale` | `loc, scale` |
| `cauchy` | `loc, scale` | `loc, scale` |
| `rayleigh` | `loc, scale` | `loc, scale` |
| `gamma` | `a, loc, scale` | `a, loc, scale` |
| `chi2` | `df, loc, scale` | `df, loc, scale` |
| `t` | `df, loc, scale` | `df, loc, scale` |
| `lognormal` | `s, loc, scale` | `s, loc, scale` |
| `weibull` | `c, loc, scale` | `c, loc, scale` |
| `pareto` | `b, loc, scale` | `b, loc, scale` |
| `beta` | `a, b, loc, scale` | `a, b, loc, scale` |
| `f` | `dfn, dfd, loc, scale` | `dfn, dfd, loc, scale` |
| `gumbel_r` | `loc, scale` | `loc, scale` |
| `gumbel_l` | `loc, scale` | `loc, scale` |
| `powerlaw` | `a, loc, scale` | `a, loc, scale` |
| `triang` | `c, loc, scale` | `c, loc, scale` |
| `genpareto` | `c, loc, scale` | `c, loc, scale` |
| `arcsine` | `loc, scale` | `loc, scale` |
| `halfnorm` | `loc, scale` | `loc, scale` |
| `halfcauchy` | `loc, scale` | `loc, scale` |
| `lomax` | `c, loc, scale` | `c, loc, scale` |
| `chi` | `df, loc, scale` | `df, loc, scale` |
| `maxwell` | `loc, scale` | `loc, scale` |
| `cosine` | `loc, scale` | `loc, scale` |
| `semicircular` | `loc, scale` | `loc, scale` |
| `anglit` | `loc, scale` | `loc, scale` |
| `moyal` | `loc, scale` | `loc, scale` |
| `bernoulli` | `p, loc` | `p, loc` |
| `poisson` | `mu, loc` | `mu, loc` |
| `geometric` | `p, loc` | `p, loc` |
| `binomial` | `n, p, loc` | `n, p, loc` |
| `negative_binomial` | `n, p, loc` | `n, p, loc` |
| `hypsecant` | `loc, scale` | `loc, scale` |
| `halflogistic` | `loc, scale` | `loc, scale` |
| `invgamma` | `a, loc, scale` | `a, loc, scale` |
| `invgauss` | `mu_shape, loc, scale` | `mu, loc, scale` |
| `levy` | `loc, scale` | `loc, scale` |
| `loglaplace` | `c, loc, scale` | `c, loc, scale` |
| `bradford` | `c, loc, scale` | `c, loc, scale` |
| `truncexpon` | `b, loc, scale` | `b, loc, scale` |
| `fisk` | `c, loc, scale` | `c, loc, scale` |
| `dweibull` | `c, loc, scale` | `c, loc, scale` |
| `alpha` | `a, loc, scale` | `a, loc, scale` |
| `fatiguelife` | `c, loc, scale` | `c, loc, scale` |
| `genlogistic` | `c, loc, scale` | `c, loc, scale` |
| `gennorm` | `beta, loc, scale` | `beta, loc, scale` |
| `nakagami` | `nu, loc, scale` | `nu, loc, scale` |
| `powernorm` | `c, loc, scale` | `c, loc, scale` |
| `loggamma` | `c, loc, scale` | `c, loc, scale` |
| `wald` | `loc, scale` | `loc, scale` |
| `gompertz` | `c, loc, scale` | `c, loc, scale` |
| `invweibull` | `c, loc, scale` | `c, loc, scale` |
| `betaprime` | `a, b, loc, scale` | `a, b, loc, scale` |
| `burr12` | `c, d, loc, scale` | `c, d, loc, scale` |
| `genhalflogistic` | `c, loc, scale` | `c, loc, scale` |
| `exponpow` | `b, loc, scale` | `b, loc, scale` |
| `exponweib` | `a, c, loc, scale` | `a, c, loc, scale` |
| `powerlognorm` | `c, s, loc, scale` | `c, s, loc, scale` |
| `levy_l` | `loc, scale` | `loc, scale` |
| `weibull_max` | `c, loc, scale` | `c, loc, scale` |
| `rdist` | `c, loc, scale` | `c, loc, scale` |
| `skewcauchy` | `a, loc, scale` | `a, loc, scale` |
| `dgamma` | `a, loc, scale` | `a, loc, scale` |
| `laplace_asymmetric` | `kappa, loc, scale` | `kappa, loc, scale` |
| `truncnorm` | `a, b, loc, scale` | `a, b, loc, scale` |
| `loguniform` | `a, b, loc, scale` | `a, b, loc, scale` |
| `foldnorm` | `c, loc, scale` | `c, loc, scale` |
| `foldcauchy` | `c, loc, scale` | `c, loc, scale` |
| `recipinvgauss` | `mu_shape, loc, scale` | `mu, loc, scale` |
| `truncpareto` | `b, c, loc, scale` | `b, c, loc, scale` |
| `exponnorm` | `k, loc, scale` | `K, loc, scale` |
| `johnsonsb` | `a, b, loc, scale` | `a, b, loc, scale` |
| `johnsonsu` | `a, b, loc, scale` | `a, b, loc, scale` |
| `trapezoid` | `c, d, loc, scale` | `c, d, loc, scale` |
| `burr` | `c, d, loc, scale` | `c, d, loc, scale` |
| `mielke` | `k, s, loc, scale` | `k, s, loc, scale` |
| `gibrat` | `loc, scale` | `loc, scale` |
| `wrapcauchy` | `c, loc, scale` | `c, loc, scale` |
| `genextreme` | `c, loc, scale` | `c, loc, scale` |
| `kappa3` | `a, loc, scale` | `a, loc, scale` |
| `kappa4` | `h, k, loc, scale` | `h, k, loc, scale` |
| `truncweibull_min` | `c, a, b, loc, scale` | `c, a, b, loc, scale` |
| `gengamma` | `a, c, loc, scale` | `a, c, loc, scale` |
| `halfgennorm` | `beta, loc, scale` | `beta, loc, scale` |
| `argus` | `chi, loc, scale` | `chi, loc, scale` |
| `erlang` | `a, loc, scale` | `a, loc, scale` |
| `crystalball` | `beta, m, loc, scale` | `beta, m, loc, scale` |
| `jf_skew_t` | `a, b, loc, scale` | `a, b, loc, scale` |
| `pearson3` | `skew, loc, scale` | `skew, loc, scale` |
| `rel_breitwigner` | `rho, loc, scale` | `rho, loc, scale` |
| `genexpon` | `a, b, c, loc, scale` | `a, b, c, loc, scale` |
| `skewnorm` | `a, loc, scale` | `a, loc, scale` |
| `tukeylambda` | `lam, loc, scale` | `lam, loc, scale` |
| `rice` | `b, loc, scale` | `b, loc, scale` |
| `dpareto_lognorm` | `u, s, a, b, loc, scale` | `u, s, a, b, loc, scale` |
| `vonmises` | `kappa, loc, scale` | `kappa, loc, scale` |
| `vonmises_line` | `kappa, loc, scale` | `kappa, loc, scale` |
| `kstwobign` | `loc, scale` | `loc, scale` |
| `irwinhall` | `n, loc, scale` | `n, loc, scale` |
| `ksone` | `n, loc, scale` | `n, loc, scale` |
| `kstwo` | `n, loc, scale` | `n, loc, scale` |
| `ncx2` | `df, nc, loc, scale` | `df, nc, loc, scale` |
| `ncf` | `dfn, dfd, nc, loc, scale` | `dfn, dfd, nc, loc, scale` |
| `randint` | `low, high, loc` | `low, high, loc` |
| `planck` | `lambda_, loc` | `lambda_, loc` |
| `dlaplace` | `a, loc` | `a, loc` |
| `logser` | `p, loc` | `p, loc` |
| `betabinom` | `n, a, b, loc` | `n, a, b, loc` |
| `hypergeom` | `m, n, draws, loc` | `M, n, N, loc` |
| `nhypergeom` | `m, n, r, loc` | `M, n, r, loc` |
| `boltzmann` | `lambda_, n, loc` | `lambda_, N, loc` |
| `betanbinom` | `n, a, b, loc` | `n, a, b, loc` |
| `yulesimon` | `alpha, loc` | `alpha, loc` |
| `zipf` | `a, loc` | `a, loc` |
| `zipfian` | `a, n, loc` | `a, n, loc` |
| `geninvgauss` | `p, b, loc, scale` | `p, b, loc, scale` |
| `norminvgauss` | `a, b, loc, scale` | `a, b, loc, scale` |
| `skellam` | `mu1, mu2, loc` | `mu1, mu2, loc` |
| `genhyperbolic` | `p, a, b, loc, scale` | `p, a, b, loc, scale` |
| `nchypergeom_fisher` | `m, n, draws, odds, loc` | `M, n, N, odds, loc` |
| `nct` | `df, nc, loc, scale` | `df, nc, loc, scale` |
| `gausshyper` | `a, b, c, z, loc, scale` | `a, b, c, z, loc, scale` |
| `landau` | `loc, scale` | `loc, scale` |
| `nchypergeom_wallenius` | `m, n, draws, odds, loc` | `M, n, N, odds, loc` |
| `poisson_binom` | `p, loc` | `p, loc` |
| `levy_stable` | `alpha, beta, loc, scale` | `alpha, beta, loc, scale` |
| `studentized_range` | `k, df, loc, scale` | `k, df, loc, scale` |
