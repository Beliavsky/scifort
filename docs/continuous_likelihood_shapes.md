# Ordinary continuous likelihood interfaces and array contracts

All 109 named native continuous families have ordinary log-likelihood and
negative log-likelihood (NNLF) interfaces: 218 C entry points and 218 Python
methods. Together with the [21 discrete families](discrete_likelihood_shapes.md),
ordinary likelihood coverage is 130 families, 302 typed C entry points and 260
Python convenience methods under `api.likelihood`.

The adapters call existing public functions in
[likelihood.f90](../src/likelihood.f90). Native declarations, summation order,
densities and numerical algorithms are unchanged; native edits document each
procedure's purpose, observation shape and empty-data behavior.

## Families and parameter order

All C parameters after `data` are binary64, including integer-valued shapes.
`loc` and `scale` are required at the C boundary and default to `0.0` and `1.0`
in Python. Other shape parameters are required and keyword-only in Python.
Each parameter's meaning/domain is documented on its native declaration and
copied into the reviewed bridge procedure. The generated header uses common
shape descriptions; this table identifies each family's order.

| Family | Native/C parameters after data | Python parameters after data |
| --- | --- | --- |
| `normal` | `loc, scale` | `loc, scale` |
| `exponential` | `loc, scale` | `loc, scale` |
| `logistic` | `loc, scale` | `loc, scale` |
| `laplace` | `loc, scale` | `loc, scale` |
| `cauchy` | `loc, scale` | `loc, scale` |
| `rayleigh` | `loc, scale` | `loc, scale` |
| `halfnorm` | `loc, scale` | `loc, scale` |
| `halfcauchy` | `loc, scale` | `loc, scale` |
| `halflogistic` | `loc, scale` | `loc, scale` |
| `gumbel_r` | `loc, scale` | `loc, scale` |
| `gumbel_l` | `loc, scale` | `loc, scale` |
| `uniform` | `loc, scale` | `loc, scale` |
| `weibull` | `c, loc, scale` | `c, loc, scale` |
| `lognormal` | `s, loc, scale` | `s, loc, scale` |
| `gamma` | `a, loc, scale` | `a, loc, scale` |
| `beta` | `a, b, loc, scale` | `a, b, loc, scale` |
| `invgamma` | `a, loc, scale` | `a, loc, scale` |
| `betaprime` | `a, b, loc, scale` | `a, b, loc, scale` |
| `burr` | `c, d, loc, scale` | `c, d, loc, scale` |
| `burr12` | `c, d, loc, scale` | `c, d, loc, scale` |
| `chi2` | `df, loc, scale` | `df, loc, scale` |
| `t` | `df, loc, scale` | `df, loc, scale` |
| `pareto` | `b, loc, scale` | `b, loc, scale` |
| `f` | `dfn, dfd, loc, scale` | `dfn, dfd, loc, scale` |
| `powerlaw` | `a, loc, scale` | `a, loc, scale` |
| `triang` | `c, loc, scale` | `c, loc, scale` |
| `genpareto` | `c, loc, scale` | `c, loc, scale` |
| `arcsine` | `loc, scale` | `loc, scale` |
| `lomax` | `c, loc, scale` | `c, loc, scale` |
| `chi` | `df, loc, scale` | `df, loc, scale` |
| `maxwell` | `loc, scale` | `loc, scale` |
| `cosine` | `loc, scale` | `loc, scale` |
| `semicircular` | `loc, scale` | `loc, scale` |
| `anglit` | `loc, scale` | `loc, scale` |
| `moyal` | `loc, scale` | `loc, scale` |
| `hypsecant` | `loc, scale` | `loc, scale` |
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
| `levy_stable` | `alpha, beta, loc, scale` | `alpha, beta, loc, scale` |
| `studentized_range` | `k, df, loc, scale` | `k, df, loc, scale` |
| `ncx2` | `df, nc, loc, scale` | `df, nc, loc, scale` |
| `ncf` | `dfn, dfd, nc, loc, scale` | `dfn, dfd, nc, loc, scale` |
| `geninvgauss` | `p, b, loc, scale` | `p, b, loc, scale` |
| `norminvgauss` | `a, b, loc, scale` | `a, b, loc, scale` |
| `genhyperbolic` | `p, a, b, loc, scale` | `p, a, b, loc, scale` |
| `nct` | `df, nc, loc, scale` | `df, nc, loc, scale` |
| `gausshyper` | `a, b, c, z, loc, scale` | `a, b, c, z, loc, scale` |
| `landau` | `loc, scale` | `loc, scale` |


Python retains SciFort family names: `normal`, `exponential`, `weibull` and
`lognormal` correspond to SciPy `norm`, `expon`, `weibull_min` and `lognorm`.
Inverse-Gaussian methods use Python `mu` for native/C `mu_shape`; exponentially
modified normal uses Python `K` for native/C `k`. Other shape names/order match
the shared SciPy convention. Existing discrete methods are unchanged.

## Native and C contracts

Every native observation vector has shape `(n_obs)`, with
`n_obs=size(data)>=0`; its length is unrestricted. The bridge uses `nobs` to
avoid conflict with shape parameter `n`. All 218 native procedures now state
this dimension and explicitly permit empty samples. Scalar parameters are
uniform across the sample; there are no parameter arrays or broadcasting in C.

Symbols are `scifort_<family>_loglikelihood_f64` and
`scifort_<family>_nnlf_f64`. Their arguments are C `int nobs`,
`const double *data`, the ordered scalar parameters, and caller-owned
`double *value` / `int *status` outputs. Generated Fortran wrappers use explicit
`data(nobs)` shapes. All buffers must be valid and disjoint, including a valid
address for an empty observation vector. Null-pointer checks are not provided.
No memory is retained and no descriptor or noninteroperable type crosses C.

| Status | Meaning and output behavior |
| ---: | --- |
| 0 | Native call completed; retain its finite, NaN or infinite result and zero sign. |
| 1 | Negative `nobs` rejected before native evaluation; `value` is unchanged. |

Numerical domain errors are native numerical results, rather than call errors.
The adapters do not clip, round, project or validate numerical parameters.
Integer-valued shapes such as sample size `n` remain real inputs checked by the
native density. Empty samples sum to zero without parameter validation, even
with invalid scale or shape; NNLF retains the resulting negative zero.
Supported density endpoints may give positive infinity, so NNLF can be negative
infinity. Finite NNLF values can also be negative. No nonnegativity restriction
is imposed on a continuous negative log likelihood.

See the [generated header](../include/scifort_generated_continuous_likelihood.h),
[explicit-shape wrappers](../src/c_api/generated/continuous_likelihood_generated.f90),
[reviewed bridge](../src/c_api/continuous_likelihood_bridge.f90), and
[generated shapes](continuous_likelihood_bridge_shapes.md).

## Numerical domains retained from native densities

These interfaces do not widen existing numerical domains or impose restrictions
from the bounded fitting/censored interfaces on ordinary likelihood evaluation.
In particular, ordinary gamma, lognormal and beta likelihoods do not require
fixed location/scale bounds; their density parameterization applies directly.

- Stable likelihoods retain the native S1 parameterization and supported
  alpha/beta subsets. See [levy_stable.f90](../src/stats/levy_stable.f90).
- Studentized-range likelihoods retain their supported degrees-of-freedom
  regimes and asymptotic branch. See
  [studentized_range.f90](../src/stats/studentized_range.f90).
- K-S and Irwin-Hall sample-size restrictions remain native density contracts;
  an adapter does not round a noninteger sample size into a supported value.
- Ordinary `vonmises` uses its native circular density; no fixed censoring branch
  is substituted. `vonmises_line` keeps its own bounded-support density.
- Noncentral, generalized-hyperbolic, truncated and other coupled-shape families
  keep their existing parameter relationships and numerical limits. Native
  density source documentation remains authoritative for those domains.

## Python use

```python
from scifort import Scifort

api = Scifort(library_path)
loglike = api.likelihood.normal_loglikelihood([0.2, 0.4, 0.7])
nll = api.likelihood.gamma_nnlf([0.2, 0.4, 0.7], a=2.0, scale=1.5)
inverse_gaussian = api.likelihood.invgauss_nnlf([0.2, 0.4, 0.7], mu=2.0)
modified_normal = api.likelihood.exponnorm_nnlf([0.2, 0.4, 0.7], K=2.0)
```

Each method takes a rank-one observation vector and uniform scalar shape,
location and scale parameters. Observations, including integer arrays/lists,
are converted to binary64 and always use the continuous real-observation path.
Methods return Python floats; native NaNs/infinities are returned without
raising. Shape/type errors raise `ValueError` or `TypeError`. Read-only and
strided arrays are accepted, and scalar array views are copied when needed to
meet the disjoint C buffer contract. Inputs are unchanged.

The low-level `api.likelihood_bridge` group exposes all 218 methods using native
parameter names and returns `ArrayResult(status, outputs)` with
`outputs['value']`. This group also retains all 84 discrete typed methods.


The separate [multidimensional likelihood group](continuous_likelihood_nd_c_api.md)
adds one-axis, all-elements and keepdims reductions for these 109 continuous
families. Existing vector routines and this guide's contracts remain unchanged.
The new bridge has explicit flat/rank/count contracts and generated shape tables.
