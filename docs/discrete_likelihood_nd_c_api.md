# Axis-aware discrete likelihoods

The `api.likelihood_nd` group now includes all 21 discrete families alongside
its continuous methods. This **SciFort extension** adds 84 C entry points:
log-likelihood and NNLF, each with real or integer observations. Numerical work
calls the existing native vector kernels; existing vector APIs are unchanged.

The [high-level facade](likelihood_facade_nd.md) also exposes these reductions
as `api.likelihood.FAMILY_*_nd` with SciPy-style aliases and automatic dtype
dispatch. The explicitly typed group documented below remains unchanged.

```python
import numpy as np

counts = np.array([[0, 1, 2], [1, 0, 3]], dtype=np.intc)
result = api.likelihood_nd.poisson_nnlf_int_nd(counts, mu=2.0, axis=0)
if result.status == 0:
    values = result.outputs["values"]  # shape (3,)

# One probability vector is shared by every observation slice.
poibin = api.likelihood_nd.poisson_binom_loglikelihood_int_nd(
    counts, p=[0.2, 0.4, 0.7], axis=1, keepdims=True)
```

## Typed Python methods

Every family has `FAMILY_loglikelihood_nd` and `FAMILY_nnlf_nd` for binary64
observations, plus `FAMILY_loglikelihood_int_nd` and `FAMILY_nnlf_int_nd` for
integer observations. Select the desired method explicitly; there is no
implicit dtype dispatch. All methods return `ArrayResult(status, outputs)`.

Integer methods require integer arrays without booleans or floating values.
Observations are checked against the C-int range before conversion, including
signed/unsigned wide integers and nonnative byte order. Use an explicitly
typed empty array, such as `np.empty(0, dtype=np.intc)`, for an empty integer
input. Integer-valued model arguments also require integers that fit C int.
The real methods retain the native real-observation and real-parameter
contracts, including fractional and off-lattice values; these are binary64
calculations. Use the integer methods when exact C-int counts are intended.

Parameters use the native names and ordering shown below. In particular,
`lambda_`, `m` and `draws` retain native names rather than the older high-level
facade's SciPy-style aliases. Existing `api.likelihood` vector methods and
their dtype dispatch/aliases remain unchanged.

Axis, keepdims, output shape, layouts and caller-buffer rules match the
[continuous reductions](continuous_likelihood_nd_c_api.md): input rank 1-15,
NumPy zero-based/negative axes or `None` for all elements, boolean keepdims,
and no axis tuples. `out` is one native float64, aligned, writable,
Fortran-contiguous ndarray of the exact result shape. Scalars are
zero-dimensional arrays. Counts/extents must fit C int and are checked before
packing/allocation. Invalid Python types or shapes raise exceptions before C.

## Shared Poisson-binomial probabilities

`p` is a required real numeric vector of independent length `ntrials>=0`.
It is shared by every slice, without broadcasting or a trial axis in the
observation tensor. Its length need not match any observation extent or the
output count. Empty p retains the native zero-trial point mass. Invalid
probabilities remain native numerical results; empty observations retain signed
zero even for invalid probabilities. Read-only, strided and nonnative-endian
probability vectors are accepted.

The generator validates this additional input against its reviewed independent
shape contract. Output overlap with the original observations **or original p**
is rejected before conversion/copying. Shared vectors are then copied so
read-only input/input aliases can cross C as disjoint buffers. Input values
remain unchanged. No probability fitting, omission policy or new RNG is added.

## C ABI, shape checks and numerical contract

The [header](../include/scifort_generated_discrete_likelihood_nd.h) declares
`scifort_FAMILY_METHOD_reduce_f64` for real observations and
`scifort_FAMILY_METHOD_reduce_int_f64` for integer observations, where METHOD
is `loglikelihood` or `nnlf`.

```text
nobs, ndim, nout, flat, dims, FAMILY_PARAMETERS..., axis, keepdims,
values, out_shape, rank_out, status
```

Poisson-binomial adds `ntrials` as the fourth argument, **before** flat and
dims; p appears in the family parameter position. Dimensions, options, integer
observations and integer model parameters are C int. Other observations,
parameters and results are binary64 doubles. The table below identifies the
integer model parameters of the integer path; the real path uses doubles.

| Buffer or option | Contract |
| --- | --- |
| `flat(nobs)` | Nonnegative count; observations in Fortran element order. |
| `dims(ndim)` | Rank in [1,15]; nonnegative extents with product equal to nobs. |
| `axis` | 0 for all elements; otherwise a one-based dimension in [1,ndim]. |
| `keepdims` | 0 drops reduced axes; 1 retains singleton extents. |
| `values(nout)` | Exact product of unreduced extents, or one for all elements. |
| `out_shape(ndim)` | Leading rank_out result extents, followed by zeros. |
| `rank_out` | Zero denotes a scalar with nout=1. |
| `p(ntrials)` | Poisson-binomial only; independent shared probabilities, including an empty vector. |

Shape products and exact capacities are checked before constructing strides.
Zeros do not hide negative extents or overflowing retained products. Empty
retained dimensions produce no values; empty reduction slices produce native
signed zero. Keepdims does not change nout.

All array buffers must be contiguous, sufficiently sized and nonoverlapping.
Pointers must be valid and non-NULL even for empty arrays (use dummy storage);
scalar output pointers must always be valid. Explicit-shape adapters cannot
check NULL pointers, allocation sizes or arbitrary C aliases.

| Status | Meaning |
| ---: | --- |
| 0 | Completed call, including native mathematical NaNs/infinities. |
| 1 | Invalid rank, extent, product, count, capacity or integer overflow. |
| 2 | Invalid axis or keepdims flag. |

Outputs other than status are undefined on failure. Invalid model parameters,
nonfinite or off-lattice observations and support endpoints follow the native
vector kernel. Empty samples return positive zero for log-likelihood and
negative zero for NNLF before numerical parameter validation. There is no new
NaN-omission or parameter-validation policy. Existing mathematical limitations
and precision behavior remain in effect.

## Families and parameter order

| Family | Native parameter order | Integer parameters in integer path |
| --- | --- | --- |
| `bernoulli` | `p`, `loc` | None |
| `poisson` | `mu`, `loc` | None |
| `geometric` | `p`, `loc` | None |
| `binomial` | `n`, `p`, `loc` | `n` |
| `negative_binomial` | `n`, `p`, `loc` | None |
| `randint` | `low`, `high`, `loc` | `low`, `high` |
| `planck` | `lambda_`, `loc` | None |
| `dlaplace` | `a`, `loc` | None |
| `logser` | `p`, `loc` | None |
| `betabinom` | `n`, `a`, `b`, `loc` | `n` |
| `hypergeom` | `m`, `n`, `draws`, `loc` | `m`, `n`, `draws` |
| `nhypergeom` | `m`, `n`, `r`, `loc` | `m`, `n`, `r` |
| `boltzmann` | `lambda_`, `n`, `loc` | `n` |
| `betanbinom` | `n`, `a`, `b`, `loc` | `n` |
| `yulesimon` | `alpha`, `loc` | None |
| `zipf` | `a`, `loc` | None |
| `zipfian` | `a`, `n`, `loc` | `n` |
| `skellam` | `mu1`, `mu2`, `loc` | None |
| `nchypergeom_fisher` | `m`, `n`, `draws`, `odds`, `loc` | `m`, `n`, `draws` |
| `nchypergeom_wallenius` | `m`, `n`, `draws`, `odds`, `loc` | `m`, `n`, `draws` |
| `poisson_binom` | `p`, `loc` | None |

## Shape documentation and verification

All public/private constrained array arguments have readable FORD shape
comments, dimension definitions and empty/capacity rules. The
[generated shape tables](discrete_likelihood_nd_bridge_shapes.md) check all 84
public contracts. The private plan and slice-index helpers adapt the existing
local checked continuous reduction logic without changing that module.
Neither shape tables nor metadata prove the numerical algorithm.

Tests compare every typed method against independent SciPy PMFs (a finite
Bernoulli convolution for Poisson-binomial) and unchanged native vector calls.
They cover axes, keepdims, ranks 1-15, layouts, integer limits, shared vectors,
empty results and aliases, plus native Fortran and C11/C++17 clients for every
new symbol. Selected continuous/power-transform Python tests cover the changed
shared helper. Existing discrete-vector regressions and the generator suite
are included; exact commands and results are in the
[Python guide](../bindings/python/README.md).

The generator extensions, native adapters and tests are MIT SciFort code;
no numerical implementation or dependency was imported. See
[provenance](../CODE_PROVENANCE.md) and the existing
[discrete likelihood contract](discrete_likelihood_shapes.md).
