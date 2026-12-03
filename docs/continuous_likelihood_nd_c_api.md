# Multidimensional continuous likelihoods

The `api.likelihood_nd` group adds log-likelihood and negative-log-likelihood
reductions for all 109 continuous families (218 C symbols). This is a
**SciFort extension**: axis reduction is an interface feature, not a new
distribution. Each slice calls the existing native vector likelihood routine;
parameterization, summation order, numerical domains and empty results remain
unchanged. Existing `api.likelihood` vector methods are unchanged. The same
group also includes [typed discrete reductions](discrete_likelihood_nd_c_api.md).

The [high-level facade](likelihood_facade_nd.md) also exposes these reductions
as `api.likelihood.FAMILY_*_nd` with existing SciPy-style parameter aliases.

```python
import numpy as np

sample = np.array([[0.2, 0.4, 0.7], [0.3, 0.5, 0.6]])
result = api.likelihood_nd.normal_nnlf_nd(sample, axis=0, keepdims=True)
if result.status == 0:
    values = result.outputs["values"]  # shape (1, 3)

# Shape parameters are shared scalars for every slice.
gamma = api.likelihood_nd.gamma_loglikelihood_nd(sample, a=2.0, axis=1)
```

## Python methods and parameter conventions

For each family in the table below there are two methods:
`FAMILY_loglikelihood_nd(data, ...)` and `FAMILY_nnlf_nd(data, ...)`.
They accept required shape parameters, `axis=None`, `keepdims=False`, the
existing scalar parameter defaults (including `loc=0`, `scale=1`), and
keyword-only `out=None`. Use parameter keywords to keep axis and model options
clear. Parameters are shared scalar values, not broadcast arrays or per-slice
models. The returned `ArrayResult` has `status` and `outputs` fields.

These generated methods preserve native parameter names, as in the existing
`likelihood_bridge` group. In particular, inverse/reciprocal inverse Gaussian
use `mu_shape`, and exponentially modified normal uses `k`. SciPy calls these
`mu` and `K`, respectively. The older `api.likelihood` facade retains its
existing SciPy-style aliases; it remains vector-only.

Input rank is 1 through 15. Axis is `None` for all elements or a zero-based
integer; negative integers count from the last axis. Axis tuples are not
supported. `keepdims` must be boolean. Scalar reductions return a
zero-dimensional ndarray in `outputs["values"]`. `out` is one native float64
ndarray of the exact result shape, aligned, writable and Fortran-contiguous;
a successful call returns that same object. Output overlap with the original
input is rejected before packing. C-order, strided, read-only and
nonnative-endian real numeric inputs are copied as needed. Scalar, boolean,
complex and text observations are rejected.

All extents and input/result counts must fit C int. Products are computed
using Python integers before packing and output allocation. No NumPy
broadcasting, RNG, parameter fitting or new NaN-omission policy is introduced.
The [reduction generator policy](../tools/cabi_generator/README.md#opt-in-multidimensional-reduction-facades)
provides this shape handling without changes to the shared Python runtime.

## C buffers, shapes and status

The [C header](../include/scifort_generated_continuous_likelihood_nd.h) declares
`scifort_FAMILY_loglikelihood_reduce_f64` and
`scifort_FAMILY_nnlf_reduce_f64`. The common argument order is:

```text
nobs, ndim, nout, flat, dims, FAMILY_PARAMETERS..., axis, keepdims,
values, out_shape, rank_out, status
```

Numerical values and scalar parameters are binary64 doubles; dimensions,
options and shape/rank/status outputs use C int. The scalar family parameters
are ordered exactly as in the table below, ending with loc and scale.

| Buffer or option | Contract |
| --- | --- |
| `flat(nobs)` | Nonnegative count; observations packed in Fortran element order. |
| `dims(ndim)` | Input rank in [1,15]; nonnegative extents with product equal to nobs. |
| `axis` | 0 reduces all elements; otherwise a one-based dimension in [1,ndim]. |
| `keepdims` | 0 drops reduced axes; 1 retains them with extent one. |
| `values(nout)` | Exact retained-element count, or one for all-elements reductions. |
| `out_shape(ndim)` | Leading rank_out result extents, followed by zeros. |
| `rank_out` | Zero means a scalar result with nout=1; otherwise the meaningful shape prefix length. |

Keepdims does not change nout. Rank-one axis reductions have a scalar result
when dropping the axis. Empty unreduced dimensions give empty outputs;
empty reduction slices give the native signed zero. For example, shape (0,3)
over C axis 1 yields three zeros, while C axis 2 yields no values.

Products, exact counts and retained products are checked before constructing
strides. A zero extent does not hide a negative extent or an overflowing
retained result. All buffers must be contiguous, sufficiently sized and
nonoverlapping. Every pointer must be valid and non-NULL, even for zero lengths
(use dummy array storage). Scalar output pointers must always be valid.
Explicit-shape adapters cannot verify actual C allocations or NULL pointers.

| Status | Meaning |
| ---: | --- |
| 0 | Valid call; native mathematical results include NaNs and infinities. |
| 1 | Invalid rank, extent, count, shape product, capacity or integer overflow. |
| 2 | Invalid axis or keepdims flag. |

Outputs other than status are undefined on failure. Invalid numerical model
parameters remain native mathematical results on status 0. Empty samples
contribute positive zero for log-likelihood and negative zero for NNLF, even
when scale or shape parameters are invalid. Empty outputs do not evaluate a
model. NaN observations, infinities, support endpoints and invalid integer-like
shapes follow the native vector kernel, including its ordering of checks.
NNLF can be negative for densities above one; it is not required to be
nonnegative. No parameter validation or summation rule is silently tightened.

## Families and scalar parameter order

The public/private native bridge array declarations all have readable shape
comments and dimension definitions. The [generated shape tables](continuous_likelihood_nd_bridge_shapes.md)
check all 218 public contracts. Axis-dependent products and buffer-count rules
are separately reviewed and checked by the bridge, not inferred from prose.
The existing native vector likelihood sources and their constraints remain
unchanged; see the [ordinary likelihood review](continuous_likelihood_shapes.md).

| Family | Scalar parameter order |
| --- | --- |
| `normal` | `loc`, `scale` |
| `exponential` | `loc`, `scale` |
| `logistic` | `loc`, `scale` |
| `laplace` | `loc`, `scale` |
| `cauchy` | `loc`, `scale` |
| `rayleigh` | `loc`, `scale` |
| `halfnorm` | `loc`, `scale` |
| `halfcauchy` | `loc`, `scale` |
| `halflogistic` | `loc`, `scale` |
| `gumbel_r` | `loc`, `scale` |
| `gumbel_l` | `loc`, `scale` |
| `uniform` | `loc`, `scale` |
| `weibull` | `c`, `loc`, `scale` |
| `lognormal` | `s`, `loc`, `scale` |
| `gamma` | `a`, `loc`, `scale` |
| `beta` | `a`, `b`, `loc`, `scale` |
| `invgamma` | `a`, `loc`, `scale` |
| `betaprime` | `a`, `b`, `loc`, `scale` |
| `burr` | `c`, `d`, `loc`, `scale` |
| `burr12` | `c`, `d`, `loc`, `scale` |
| `chi2` | `df`, `loc`, `scale` |
| `t` | `df`, `loc`, `scale` |
| `pareto` | `b`, `loc`, `scale` |
| `f` | `dfn`, `dfd`, `loc`, `scale` |
| `powerlaw` | `a`, `loc`, `scale` |
| `triang` | `c`, `loc`, `scale` |
| `genpareto` | `c`, `loc`, `scale` |
| `arcsine` | `loc`, `scale` |
| `lomax` | `c`, `loc`, `scale` |
| `chi` | `df`, `loc`, `scale` |
| `maxwell` | `loc`, `scale` |
| `cosine` | `loc`, `scale` |
| `semicircular` | `loc`, `scale` |
| `anglit` | `loc`, `scale` |
| `moyal` | `loc`, `scale` |
| `hypsecant` | `loc`, `scale` |
| `invgauss` | `mu_shape`, `loc`, `scale` |
| `levy` | `loc`, `scale` |
| `loglaplace` | `c`, `loc`, `scale` |
| `bradford` | `c`, `loc`, `scale` |
| `truncexpon` | `b`, `loc`, `scale` |
| `fisk` | `c`, `loc`, `scale` |
| `dweibull` | `c`, `loc`, `scale` |
| `alpha` | `a`, `loc`, `scale` |
| `fatiguelife` | `c`, `loc`, `scale` |
| `genlogistic` | `c`, `loc`, `scale` |
| `gennorm` | `beta`, `loc`, `scale` |
| `nakagami` | `nu`, `loc`, `scale` |
| `powernorm` | `c`, `loc`, `scale` |
| `loggamma` | `c`, `loc`, `scale` |
| `wald` | `loc`, `scale` |
| `gompertz` | `c`, `loc`, `scale` |
| `invweibull` | `c`, `loc`, `scale` |
| `genhalflogistic` | `c`, `loc`, `scale` |
| `exponpow` | `b`, `loc`, `scale` |
| `exponweib` | `a`, `c`, `loc`, `scale` |
| `powerlognorm` | `c`, `s`, `loc`, `scale` |
| `levy_l` | `loc`, `scale` |
| `weibull_max` | `c`, `loc`, `scale` |
| `rdist` | `c`, `loc`, `scale` |
| `skewcauchy` | `a`, `loc`, `scale` |
| `dgamma` | `a`, `loc`, `scale` |
| `laplace_asymmetric` | `kappa`, `loc`, `scale` |
| `truncnorm` | `a`, `b`, `loc`, `scale` |
| `loguniform` | `a`, `b`, `loc`, `scale` |
| `foldnorm` | `c`, `loc`, `scale` |
| `foldcauchy` | `c`, `loc`, `scale` |
| `recipinvgauss` | `mu_shape`, `loc`, `scale` |
| `truncpareto` | `b`, `c`, `loc`, `scale` |
| `exponnorm` | `k`, `loc`, `scale` |
| `johnsonsb` | `a`, `b`, `loc`, `scale` |
| `johnsonsu` | `a`, `b`, `loc`, `scale` |
| `trapezoid` | `c`, `d`, `loc`, `scale` |
| `mielke` | `k`, `s`, `loc`, `scale` |
| `gibrat` | `loc`, `scale` |
| `wrapcauchy` | `c`, `loc`, `scale` |
| `genextreme` | `c`, `loc`, `scale` |
| `kappa3` | `a`, `loc`, `scale` |
| `kappa4` | `h`, `k`, `loc`, `scale` |
| `truncweibull_min` | `c`, `a`, `b`, `loc`, `scale` |
| `gengamma` | `a`, `c`, `loc`, `scale` |
| `halfgennorm` | `beta`, `loc`, `scale` |
| `argus` | `chi`, `loc`, `scale` |
| `erlang` | `a`, `loc`, `scale` |
| `crystalball` | `beta`, `m`, `loc`, `scale` |
| `jf_skew_t` | `a`, `b`, `loc`, `scale` |
| `pearson3` | `skew`, `loc`, `scale` |
| `rel_breitwigner` | `rho`, `loc`, `scale` |
| `genexpon` | `a`, `b`, `c`, `loc`, `scale` |
| `skewnorm` | `a`, `loc`, `scale` |
| `tukeylambda` | `lam`, `loc`, `scale` |
| `rice` | `b`, `loc`, `scale` |
| `dpareto_lognorm` | `u`, `s`, `a`, `b`, `loc`, `scale` |
| `vonmises` | `kappa`, `loc`, `scale` |
| `vonmises_line` | `kappa`, `loc`, `scale` |
| `kstwobign` | `loc`, `scale` |
| `irwinhall` | `n`, `loc`, `scale` |
| `ksone` | `n`, `loc`, `scale` |
| `kstwo` | `n`, `loc`, `scale` |
| `levy_stable` | `alpha`, `beta`, `loc`, `scale` |
| `studentized_range` | `k`, `df`, `loc`, `scale` |
| `ncx2` | `df`, `nc`, `loc`, `scale` |
| `ncf` | `dfn`, `dfd`, `nc`, `loc`, `scale` |
| `geninvgauss` | `p`, `b`, `loc`, `scale` |
| `norminvgauss` | `a`, `b`, `loc`, `scale` |
| `genhyperbolic` | `p`, `a`, `b`, `loc`, `scale` |
| `nct` | `df`, `nc`, `loc`, `scale` |
| `gausshyper` | `a`, `b`, `c`, `z`, `loc`, `scale` |
| `landau` | `loc`, `scale` |

## Verification and provenance

The interface tests compare all families against installed public SciPy logpdf
sums and repeated native vector calls. Independent NumPy indexing checks axes
without duplicating the Fortran flat-index algorithm. A native Fortran test
compares every C symbol against the public vector functions, including NaN,
infinity, invalid scale, every rank-two axis/keepdims choice and empty signed
zeros. Separate tests exercise ranks 1 through 15, statuses, buffer layouts,
aliases and C11/C++17 clients. The existing continuous likelihood interface
regressions are included. Exact commands, compiler versions and results are
recorded in the [Python guide](../bindings/python/README.md).

All code is MIT SciFort code. Shape products and column-major slice selection
adapt the existing local power-transform bridge; family dispatch forwards the
existing local continuous likelihood bridge. No external numerical routine,
coefficient or new dependency was imported. See [provenance](../CODE_PROVENANCE.md).
