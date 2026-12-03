# Shaped sampling with broadcast parameters

All 130 univariate families have `api.sampling.FAMILY_nd` methods and matching
native/C adapters. Shaped sampling with per-draw parameters is a **SciFort
extension**. These interfaces delegate to the existing
[vector samplers](sampling_shapes.md); they introduce no new random algorithm,
quantile approximation or hidden RNG state.

```python
import numpy as np

# api is an existing scifort.Scifort shared-library instance.
state = api.rng(12345)
saved = state.state
draws = api.sampling.normal_nd(
    state, (2, 3), loc=[[0.], [10.]], scale=[1., 2., 3.])

state.set_state(saved)
out = np.empty((2, 3))
api.sampling.normal_nd(state, loc=[[0.], [10.]], scale=[1., 2., 3.], out=out)
assert np.array_equal(draws, out)

# The final probability axis holds trials; preceding axes broadcast over draws.
counts = api.sampling.poisson_binom_nd(
    state, (2, 2), p=[[.1, .3, .7], [.2, .5, .9]], loc=[[0.], [2.]])
```

## Shapes and draw order

`size=None` infers the output shape by broadcasting parameter arrays. An integer
requests a vector of that length; a tuple requests that exact shape. Parameters
must broadcast to the requested shape. Scalar parameters with `size=None`, or
`size=()`, produce a zero-dimensional float64 NumPy array. Output rank may be
zero through fifteen; empty extents are permitted. Every extent and the total
sample count must fit C `int`.

Parameters keep the existing family names, public aliases and keyword-only
defaults. Integer-valued discrete parameters remain binary64 and follow native
validation rules. Discrete samples also return float64. Parameters must be real
numeric arrays or scalars; booleans, complex and object arrays are rejected.

For Poisson-binomial, `p` has shape `batch_shape + (n_prob,)`: the last dimension
contains Bernoulli probabilities, not additional draws. The leading dimensions
broadcast with `loc` and `size`. A vector supplies one shared probability set.
`n_prob` may be zero; native invalid-probability behavior then applies to every
requested draw. The probability matrix element count must also fit C `int`.

Draws visit the broadcast output in **Fortran order**, with the first index
varying fastest. Each draw calls the existing one-element vector sampler with
that position's parameters, using the same supplied state. Output storage order
does not change this sequence. With scalar parameters, flattening the result in
Fortran order exactly reproduces the existing vector sampler and final state.
Splitting the same ordered parameter sequence across calls preserves the stream.
Rearranging a shape or parameter grid can change which stream draws reach each
position. NumPy/SciPy stream equality is not promised.

Native invalid parameters retain their existing NaN and state-consumption
behavior; they do not become call-level errors. A later valid position is still
sampled. Do not infer state advancement from element count: Poisson-binomial
and Wallenius sampling, in particular, have family-specific consumption rules.

## Storage and errors

`state` must belong to the same library instance. It is the only RNG state used
or modified. Empty calls validate serialized state and consume no draws.
Never concurrently mutate the same state object.

Input parameters may be strided, read-only, nonnative byte order or aliased with
each other. They are copied into disjoint native buffers before sampling.
`out`, when supplied, must be a writable, aligned, native float64 NumPy array
with the exact output shape and contiguous C or Fortran storage. It must not
overlap original parameter storage or serialized state. Validation errors raise
before any draw; invalid state preserves state and `out`. Native numerical NaNs
are successful call results and are copied into `out`.

## Native Fortran and C

The [native bridge](../src/c_api/sampling_nd_bridge.f90) uses assumed-shape
parameter vectors and `samples(:)` of common length `n_samples`, defined as
`size(loc)`. Poisson-binomial instead takes `p(n_prob,n_samples)` with an
independent nonnegative trial count. Every constrained array has a declaration
comment and reviewed structured dimensions. See the
[generated shape table](sampling_nd_bridge_shapes.md).

The [generated wrappers](../src/c_api/generated/sampling_nd_generated.f90)
expose interoperable explicit-shape arrays, declared in
[scifort_generated_sampling_nd.h](../include/scifort_generated_sampling_nd.h):

```c
void scifort_normal_rvs_nd_f64(int n_samples, int64_t *state,
    double *samples, const double *loc, const double *scale, int *status);

void scifort_poisson_binom_rvs_nd_f64(int n_samples, int n_prob,
    int64_t *state, double *samples, const double *p, const double *loc, int *status);
```

All pointers must be valid, aligned, correctly sized and disjoint, including
empty arrays. Buffers are caller-owned and arrays are contiguous column-major.
The serialized state has the existing caller-owned recurrence components from
[scifort_rng.h](../include/scifort_rng.h). Status 0 means sampling completed,
1 indicates invalid extents/shapes/products, and 4 indicates invalid serialized
state. Call-level errors perform no draws. Numerical parameter validity is not
certified by status 0. The native bridge itself accepts a native `rng_state`;
serialized-state validation belongs to the generated C wrapper.

Raw `api.sampling_nd.FAMILY_nd` methods accept already expanded parameter
vectors (or the probability matrix), explicit state and optional output
dictionaries. They return `ArrayResult`. The high-level methods perform shape
and broadcasting operations in Python, then make one C call per method call.
They do not run sampling concurrently or promise a speedup over a scalar-
parameter vector call. Existing numerical domain, tail and performance limits
remain applicable.
