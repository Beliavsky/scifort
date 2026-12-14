# Aggregate distribution scores

These SciFort extension methods expose all 130 native aggregate distribution
scores through 151 generated C/Python entries, including 21 integer-observation
overloads. A score is the gradient of the log likelihood summed over an
observation vector. Numerical implementations remain in
[scifort_score](../src/score.f90), with their existing parameter domains,
approximations, endpoint behavior and nonregular derivatives.

Given a `Scifort` instance `api`:

```python
gradient = api.score.aggregate.normal([-1.0, 0.5, 2.0], loc=0.2, scale=1.3)
names = api.score.aggregate.component_names("normal")  # ("loc", "scale")

probabilities = [0.2, 0.4, 0.7]
gradient_p = api.score.aggregate.poisson_binom([1, 2], p=probabilities)
names_p = api.score.aggregate.component_names("poisson_binom", p=probabilities)
families = api.score.aggregate.families
```

The result is a one-dimensional NumPy binary64 array. `out=` can supply a
writable binary64 destination of the exact result shape. Observations must be a
one-dimensional real numeric array; read-only, strided and non-native-endian
inputs are accepted. Masked arrays are rejected. Integer-observation overloads
are selected when the data and relevant shape-parameter types match; explicitly
integer observations must fit a C integer. Continuous-family observations use
binary64, including when supplied as integers.

`api.score.aggregate.evaluate(family, data, **parameters)` provides the same
operation with a runtime family name. Shape-parameter names follow the native
score declarations. Planck and Boltzmann use Python `lambda_` for Fortran
`lambda`. Omitting `loc` or `scale` preserves native optional-argument defaults.
These aggregate methods complement the existing
[standardized pointwise score methods](score_batch_c_api.md) on `api.score`.

For Poisson-binomial scores, observation and probability lengths are independent.
The result has one component per probability, in input order. Other result sizes
are fixed by the family. Fixed integer population/count parameters and discrete
support shifts are excluded where shown in the table below. Negative-binomial
`n` retains its native real-shape derivative. Erlang retains the native gamma
score parameterization. Irwin-Hall, `ksone` and `kstwo` keep `n` fixed and return
location/scale derivatives.
Irwin-Hall and one-sided Kolmogorov sample counts must be finite integers in
`1 <= n < huge(0)` for the native default-integer kind. Invalid counts produce
native NaNs before integer conversion or recurrence allocation.

Empty observation buffers are allowed. Native rules still determine results for
invalid parameters. NaNs and infinities are retained as numerical results;
transport success does not certify numerical validity. Randint, hypergeometric
and negative-hypergeometric scores have zero components even when numerical
inputs are invalid. Use the likelihood API when a numerical validity check is
needed for these families.

## C and Fortran contracts

The generated [C header](../include/scifort_generated_aggregate_scores.h) and
[shape reference](aggregate_scores_shapes.md) describe every entry. Fortran
programmers can inspect the generated
[forwarding procedures](../src/c_api/generated/aggregate_scores_bridge.f90) and
[explicit-shape C adapters](../src/c_api/generated/aggregate_scores_generated.f90).

For example, `scifort_aggregate_normal_score_f64` takes `ndata`, exact `nscore=2`,
the observation buffer, separate presence/value pairs for optional location and
scale, the gradient buffer and an integer status output. Presence flags are zero
or one. The value is ignored when its flag is zero. Discrete overloads have
`_score_real_f64` or `_score_int_f64` suffixes; continuous entries use
`_score_f64`. All floating-point buffers/scalars are C `double`. Explicit lengths,
integer dummies in integer overloads, and presence/status fields use C `int`.
Population/count parameters declared real remain C `double`.

Pass valid nonoverlapping caller-owned buffers in column-major order; vectors
have one extent. Use a valid dummy pointer for a zero-length buffer. `nscore`
must equal the family's component count, including zero; it is not a capacity.
Poisson-binomial entries instead derive the result extent from `nprob`.
No Fortran descriptor, allocation or logical value crosses C.

The development shared-library builder uses GNU Fortran `-frecursive` so
independent foreign calls also work with runtime recursion checks, including
shared elemental helpers. Apply the same option to a GNU FPM build used for
concurrent C clients:

```bat
fpm build --profile debug --flag "-frecursive"
```

Status zero means the call completed. Status nine indicates invalid extents,
presence flags or result shape. Invalid extents/flags return before the native
call and leave outputs untouched. A result-shape rejection clears the supplied
gradient section to zero without writing beyond it. Native numerical NaNs retain
status zero. Python raises for transport errors and returns native numerical
results unchanged.

All wrappers are generated from the reviewed
[forwarding recipe](../bindings/cabi_config/forwarding/aggregate_scores.json),
[C policy](../bindings/cabi_config/aggregate_scores.json) and
[Python policy](../bindings/cabi_config/python.json). The Python aggregate facade
uses generated argument metadata for type-based dispatch; it contains no score
algorithms.

## Gradient components

Components appear in the order below. `p[i]` labels use zero-based Python indices;
the corresponding native Fortran component is `score(i+1)`.

Square brackets mark optional inputs.

| Family | Shape/optional parameters | Gradient components | Integer data overload |
| --- | --- | --- | --- |
| `alpha` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `anglit` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `arcsine` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `argus` | `chi`, `[loc]`, `[scale]` | `chi`, `loc`, `scale` | no |
| `bernoulli` | `p`, `[loc]` | `p` | yes |
| `beta` | `a`, `b`, `[loc]`, `[scale]` | `a`, `b`, `loc`, `scale` | no |
| `betabinom` | `n`, `a`, `b`, `[loc]` | `a`, `b` | yes |
| `betanbinom` | `n`, `a`, `b`, `[loc]` | `a`, `b` | yes |
| `betaprime` | `a`, `b`, `[loc]`, `[scale]` | `a`, `b`, `loc`, `scale` | no |
| `binomial` | `n`, `p`, `[loc]` | `p` | yes |
| `boltzmann` | `lambda_`, `n`, `[loc]` | `lambda_` | yes |
| `bradford` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `burr` | `c`, `d`, `[loc]`, `[scale]` | `c`, `d`, `loc`, `scale` | no |
| `burr12` | `c`, `d`, `[loc]`, `[scale]` | `c`, `d`, `loc`, `scale` | no |
| `cauchy` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `chi` | `df`, `[loc]`, `[scale]` | `df`, `loc`, `scale` | no |
| `chi2` | `df`, `[loc]`, `[scale]` | `df`, `loc`, `scale` | no |
| `cosine` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `crystalball` | `beta`, `m`, `[loc]`, `[scale]` | `beta`, `m`, `loc`, `scale` | no |
| `dgamma` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `dlaplace` | `a`, `[loc]` | `a` | yes |
| `dpareto_lognorm` | `u`, `s`, `a`, `b`, `[loc]`, `[scale]` | `u`, `s`, `a`, `b`, `loc`, `scale` | no |
| `dweibull` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `erlang` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `exponential` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `exponnorm` | `k`, `[loc]`, `[scale]` | `k`, `loc`, `scale` | no |
| `exponpow` | `b`, `[loc]`, `[scale]` | `b`, `loc`, `scale` | no |
| `exponweib` | `a`, `c`, `[loc]`, `[scale]` | `a`, `c`, `loc`, `scale` | no |
| `f` | `dfn`, `dfd`, `[loc]`, `[scale]` | `dfn`, `dfd`, `loc`, `scale` | no |
| `fatiguelife` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `fisk` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `foldcauchy` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `foldnorm` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `gamma` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `gausshyper` | `a`, `b`, `c`, `zshape`, `[loc]`, `[scale]` | `a`, `b`, `c`, `zshape`, `loc`, `scale` | no |
| `genexpon` | `a`, `b`, `c`, `[loc]`, `[scale]` | `a`, `b`, `c`, `loc`, `scale` | no |
| `genextreme` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `gengamma` | `a`, `c`, `[loc]`, `[scale]` | `a`, `c`, `loc`, `scale` | no |
| `genhalflogistic` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `genhyperbolic` | `p`, `a`, `b`, `[loc]`, `[scale]` | `p`, `a`, `b`, `loc`, `scale` | no |
| `geninvgauss` | `p`, `b`, `[loc]`, `[scale]` | `p`, `b`, `loc`, `scale` | no |
| `genlogistic` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `gennorm` | `beta`, `[loc]`, `[scale]` | `beta`, `loc`, `scale` | no |
| `genpareto` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `geometric` | `p`, `[loc]` | `p` | yes |
| `gibrat` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `gompertz` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `gumbel_l` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `gumbel_r` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `halfcauchy` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `halfgennorm` | `beta`, `[loc]`, `[scale]` | `beta`, `loc`, `scale` | no |
| `halflogistic` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `halfnorm` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `hypergeom` | `m`, `n`, `draws`, `[loc]` | empty | yes |
| `hypsecant` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `invgamma` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `invgauss` | `mu_shape`, `[loc]`, `[scale]` | `mu_shape`, `loc`, `scale` | no |
| `invweibull` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `irwinhall` | `n`, `[loc]`, `[scale]` | `loc`, `scale` | no |
| `jf_skew_t` | `a`, `b`, `[loc]`, `[scale]` | `a`, `b`, `loc`, `scale` | no |
| `johnsonsb` | `a`, `b`, `[loc]`, `[scale]` | `a`, `b`, `loc`, `scale` | no |
| `johnsonsu` | `a`, `b`, `[loc]`, `[scale]` | `a`, `b`, `loc`, `scale` | no |
| `kappa3` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `kappa4` | `h`, `k`, `[loc]`, `[scale]` | `h`, `k`, `loc`, `scale` | no |
| `ksone` | `n`, `[loc]`, `[scale]` | `loc`, `scale` | no |
| `kstwo` | `n`, `[loc]`, `[scale]` | `loc`, `scale` | no |
| `kstwobign` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `landau` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `laplace` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `laplace_asymmetric` | `kappa`, `[loc]`, `[scale]` | `kappa`, `loc`, `scale` | no |
| `levy` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `levy_l` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `levy_stable` | `alpha`, `beta`, `[loc]`, `[scale]` | `alpha`, `beta`, `loc`, `scale` | no |
| `loggamma` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `logistic` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `loglaplace` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `lognormal` | `s`, `[loc]`, `[scale]` | `s`, `loc`, `scale` | no |
| `logser` | `p`, `[loc]` | `p` | yes |
| `loguniform` | `a`, `b`, `[loc]`, `[scale]` | `a`, `b`, `loc`, `scale` | no |
| `lomax` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `maxwell` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `mielke` | `k`, `s`, `[loc]`, `[scale]` | `k`, `s`, `loc`, `scale` | no |
| `moyal` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `nakagami` | `nu`, `[loc]`, `[scale]` | `nu`, `loc`, `scale` | no |
| `ncf` | `dfn`, `dfd`, `nc`, `[loc]`, `[scale]` | `dfn`, `dfd`, `nc`, `loc`, `scale` | no |
| `nchypergeom_fisher` | `m`, `n`, `draws`, `odds`, `[loc]` | `odds` | yes |
| `nchypergeom_wallenius` | `m`, `n`, `draws`, `odds`, `[loc]` | `odds` | yes |
| `nct` | `df`, `nc`, `[loc]`, `[scale]` | `df`, `nc`, `loc`, `scale` | no |
| `ncx2` | `df`, `nc`, `[loc]`, `[scale]` | `df`, `nc`, `loc`, `scale` | no |
| `negative_binomial` | `n`, `p`, `[loc]` | `n`, `p` | yes |
| `nhypergeom` | `m`, `n`, `r`, `[loc]` | empty | yes |
| `normal` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `norminvgauss` | `a`, `b`, `[loc]`, `[scale]` | `a`, `b`, `loc`, `scale` | no |
| `pareto` | `b`, `[loc]`, `[scale]` | `b`, `loc`, `scale` | no |
| `pearson3` | `skew`, `[loc]`, `[scale]` | `skew`, `loc`, `scale` | no |
| `planck` | `lambda_`, `[loc]` | `lambda_` | yes |
| `poisson` | `mu`, `[loc]` | `mu` | yes |
| `poisson_binom` | `p`, `[loc]` | `p[0]`, ..., `p[nprob-1]` | yes |
| `powerlaw` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `powerlognorm` | `c`, `s`, `[loc]`, `[scale]` | `c`, `s`, `loc`, `scale` | no |
| `powernorm` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `randint` | `low`, `high`, `[loc]` | empty | yes |
| `rayleigh` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `rdist` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `recipinvgauss` | `mu_shape`, `[loc]`, `[scale]` | `mu_shape`, `loc`, `scale` | no |
| `rel_breitwigner` | `rho`, `[loc]`, `[scale]` | `rho`, `loc`, `scale` | no |
| `rice` | `b`, `[loc]`, `[scale]` | `b`, `loc`, `scale` | no |
| `semicircular` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `skellam` | `mu1`, `mu2`, `[loc]` | `mu1`, `mu2` | yes |
| `skewcauchy` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `skewnorm` | `a`, `[loc]`, `[scale]` | `a`, `loc`, `scale` | no |
| `studentized_range` | `k`, `df`, `[loc]`, `[scale]` | `k`, `df`, `loc`, `scale` | no |
| `t` | `df`, `[loc]`, `[scale]` | `df`, `loc`, `scale` | no |
| `trapezoid` | `c`, `d`, `[loc]`, `[scale]` | `c`, `d`, `loc`, `scale` | no |
| `triang` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `truncexpon` | `b`, `[loc]`, `[scale]` | `b`, `loc`, `scale` | no |
| `truncnorm` | `a`, `b`, `[loc]`, `[scale]` | `a`, `b`, `loc`, `scale` | no |
| `truncpareto` | `b`, `c`, `[loc]`, `[scale]` | `b`, `c`, `loc`, `scale` | no |
| `truncweibull_min` | `c`, `a`, `b`, `[loc]`, `[scale]` | `c`, `a`, `b`, `loc`, `scale` | no |
| `tukeylambda` | `lam`, `[loc]`, `[scale]` | `lam`, `loc`, `scale` | no |
| `uniform` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `vonmises` | `kappa`, `[loc]`, `[scale]` | `kappa`, `loc`, `scale` | no |
| `vonmises_line` | `kappa`, `[loc]`, `[scale]` | `kappa`, `loc`, `scale` | no |
| `wald` | `[loc]`, `[scale]` | `loc`, `scale` | no |
| `weibull` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `weibull_max` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `wrapcauchy` | `c`, `[loc]`, `[scale]` | `c`, `loc`, `scale` | no |
| `yulesimon` | `alpha`, `[loc]` | `alpha` | yes |
| `zipf` | `a`, `[loc]` | `a` | yes |
| `zipfian` | `a`, `n`, `[loc]` | `a` | yes |

## Validation

The [integration tests](../bindings/python/tests/test_aggregate_scores_c_api.py)
compare all 151 entries with direct native calls in six regimes: ordinary,
empty, NaN observations, NaN parameters, omitted options and infinite
observations. They also cover independent analytic/density derivative references,
Poisson-binomial probability derivatives, integer dispatch, buffer shapes,
aliasing, masked inputs, concurrent calls and strict C11/C++11 clients.
