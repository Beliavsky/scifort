# Ordinary discrete likelihood interfaces and array contracts

All 21 native discrete families have ordinary log-likelihood and negative
log-likelihood (NNLF) interfaces: 84 C entry points covering both real and integer
observations, plus 42 Python convenience methods. They call the existing public
generics in [likelihood.f90](../src/likelihood.f90); numerical algorithms and
native overloads are unchanged. This batch adds no censored discrete methods.

## Families and parameter order

Each C entry point takes observation count `nobs` and `data(nobs)`, followed by
the parameters below, then caller-owned `value` and integer `status` outputs.
Poisson-binomial additionally takes `ntrials` before `data`; `p(ntrials)` is its
probability vector. C parameter names follow native lowercase names except
`lambda_`, which avoids the Python keyword `lambda`. Python uses SciPy names
`M`, `N`, and `lambda_` where shown. There is no `scale` parameter.

| Family | Native parameters after data | Python parameters after data | Integer scalar parameters in integer-observation overload |
| --- | --- | --- | --- |
| `bernoulli` | `p, loc` | `p, loc` | None |
| `poisson` | `mu, loc` | `mu, loc` | None |
| `geometric` | `p, loc` | `p, loc` | None |
| `binomial` | `n, p, loc` | `n, p, loc` | `n` |
| `negative_binomial` | `n, p, loc` | `n, p, loc` | None |
| `randint` | `low, high, loc` | `low, high, loc` | `low, high` |
| `planck` | `lambda, loc` | `lambda_, loc` | None |
| `dlaplace` | `a, loc` | `a, loc` | None |
| `logser` | `p, loc` | `p, loc` | None |
| `betabinom` | `n, a, b, loc` | `n, a, b, loc` | `n` |
| `hypergeom` | `m, n, draws, loc` | `M, n, N, loc` | `m, n, draws` |
| `nhypergeom` | `m, n, r, loc` | `M, n, r, loc` | `m, n, r` |
| `boltzmann` | `lambda, n, loc` | `lambda_, N, loc` | `n` |
| `betanbinom` | `n, a, b, loc` | `n, a, b, loc` | `n` |
| `yulesimon` | `alpha, loc` | `alpha, loc` | None |
| `zipf` | `a, loc` | `a, loc` | None |
| `zipfian` | `a, n, loc` | `a, n, loc` | `n` |
| `skellam` | `mu1, mu2, loc` | `mu1, mu2, loc` | None |
| `nchypergeom_fisher` | `m, n, draws, odds, loc` | `M, n, N, odds, loc` | `m, n, draws` |
| `nchypergeom_wallenius` | `m, n, draws, odds, loc` | `M, n, N, odds, loc` | `m, n, draws` |
| `poisson_binom` | `p, loc` | `p, loc` | None |


The meaning of `n` depends on the family: trial count for binomial/beta-binomial,
required successes for negative-binomial/beta-negative-binomial, marked-object
count for the hypergeometric families, support size for Boltzmann, and upper
support bound for Zipfian. `draws`/`N` is sample size, and negative-hypergeometric
`r` is the required failure count. Randint's `low` is inclusive and `high` is
exclusive, before applying `loc`.

`loc` is required at the C boundary and defaults to zero in Python. The native
support-shift conventions and parameter domains remain in force. In particular,
negative-binomial likelihood `n` may be real and positive, including with integer
observations; the integer restriction in the bounded fitting API is not applied
to likelihood evaluation. Count parameters in the real-observation overloads
are binary64 values checked by the native PMF, rather than truncated by the
adapter. Hypergeometric population/sample relationships and the native numerical
limits still apply. See the native dummy-argument comments for each parameter's
meaning and domain.

## Native and C array contracts

- Native `data(:)` has shape `(n_obs)` with `n_obs=size(data)>=0`. Its length is
  unrestricted. The adapter uses the corresponding name `nobs` to avoid conflict
  with scalar shape parameter `n`.
- Native Poisson-binomial `p(:)` has shape `(n_trials)` with
  `n_trials=size(p)>=0`, independent of observation count. The adapter uses
  `ntrials`. Each probability must be finite and in `[0,1]` for a nonempty sample
  to have a valid likelihood, and that sample requires at least one trial.
- All 84 native specifics document observation dimensions and empty-data
  behavior. The four Poisson-binomial specifics also document the independent
  probability-vector dimension. No fixed relationship between these lengths is
  imposed.
- Generated `bind(c)` wrappers use explicit shapes and scalar interoperable
  types. Buffers must be valid and disjoint, including valid addresses for
  zero-length arrays. Null-pointer checks are not provided. No memory is retained;
  scalar outputs belong to the caller. No descriptor or derived type crosses C.

The C symbols are `scifort_<family>_<method>_f64` and
`scifort_<family>_<method>_int_f64`, where `method` is `loglikelihood` or `nnlf`.
The second form uses C `int` observations and the integer scalar parameters
identified in the table; all remaining parameters and results are binary64.
Dimensions are C `int`. See the
[generated header](../include/scifort_generated_discrete_likelihood.h),
[explicit-shape wrappers](../src/c_api/generated/discrete_likelihood_generated.f90),
and [generated shape documentation](discrete_likelihood_bridge_shapes.md).

## Numerical results and status

| Status | Meaning and output behavior |
| ---: | --- |
| 0 | Native call completed; `value` is its unmodified result, which may be finite, NaN or infinite. |
| 1 | A negative observation or probability-vector extent was rejected before calling native code; `value` is unchanged. |

Invalid numerical parameters are native numerical results, rather than call
errors. Unsupported observations normally give log likelihood `-infinity` and
NNLF `+infinity`; NaN observations/parameters follow the native PMF's behavior.
Real observations are never rounded or truncated onto a lattice.

Empty observations contribute zero (NNLF generally negative zero), without
validating parameter values. Thus an empty sample with invalid parameters or an
empty Poisson-binomial probability vector still contributes zero. With a
nonempty sample, an empty Poisson-binomial probability vector gives NaN. These
are the existing native reduction semantics; the adapter does not add numerical
validation or change summation order.

## Python use

```python
from scifort import Scifort

api = Scifort(library_path)
loglike = api.likelihood.poisson_loglikelihood([0, 1, 2], mu=2.0)
nll = api.likelihood.hypergeom_nnlf([0, 1, 2], M=12, n=5, N=4)
mixed = api.likelihood.negative_binomial_nnlf([0, 1, 2], n=2.5, p=0.4)
varying = api.likelihood.poisson_binom_nnlf([0, 1, 2], p=[0.2, 0.4, 0.7])
```

Each family has `api.likelihood.<family>_loglikelihood(data, **parameters)` and
`api.likelihood.<family>_nnlf(data, **parameters)`. Parameters are keyword-only;
all except `loc=0.0` are required. Methods return Python floats and retain native
NaN, infinity and zero signs.

Integer observations select the integer overload when all integer scalar
parameters in the table also have integer types. Otherwise, Python selects the
real overload; a real shape/count is passed unchanged for native validation.
Integer arrays and integer lists are checked against the signed C integer range
before conversion; mixed signed/large integer lists cannot silently become
floating-point observations. Integer scalar parameters in the integer overload
must also fit C `int`. Users can explicitly pass real observations/parameters
when selecting the binary64 overload.

Shape/type/range failures raise `ValueError` or `TypeError`. Numerical NaNs and
infinities are returned without raising. Read-only/strided inputs are accepted;
the facade copies aliased inputs when needed to supply disjoint C buffers.
The low-level `api.likelihood_bridge` group exposes all 84 typed methods and
returns `ArrayResult(status, outputs)`, with `outputs['value']` holding the result.
Its parameter names are those in the second table column, except `lambda_`.


The same Python facade also provides
[ordinary continuous likelihoods for 109 families](continuous_likelihood_shapes.md).
Those methods always use binary64 observations and do not change the discrete
dtype/range/overload contracts documented here.


The [typed multidimensional likelihood interfaces](discrete_likelihood_nd_c_api.md)
now add one-axis/all-elements reductions and keepdims for all 21 families.
Integer observations and integer model parameters retain their native types;
Poisson-binomial probabilities have an independent shared vector length.
Existing vector contracts and numerical kernels are unchanged.
