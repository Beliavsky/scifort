# Parameter-batched multivariate sampling

These interfaces are a **SciFort extension** to the native single-draw samplers.
They draw once per parameter slice using one explicit, caller-owned RNG stream.
The numerical algorithms and existing single-parameter `rvs_array` interfaces
are unchanged. SciPy uses different random generators and sampling algorithms;
matching SciPy's seeded sample sequence is not a compatibility promise.

## Methods and shapes

The Python facade is `api.multivariate_sampling`. Parameters have trailing event
axes and broadcast leading batch axes. Every parameter is explicit. Use scalar
parameters, zero means, identity matrices or repeated parameter arrays when
appropriate. A scalar batch returns just the event shape; it does not add a
length-one sample axis.

| Method | Parameter event shapes | Sample event shape | Sample dtype |
| --- | --- | --- | --- |
| `dirichlet(state, alpha)` | `alpha: (k)` | `(k)` | float64 |
| `multinomial(state, n, p)` | `n: ()`, `p: (k)` | `(k)` | intc |
| `multivariate_hypergeom(state, m, n)` | `m: (k)`, `n: ()` | `(k)` | intc |
| `random_table(state, row, col)` | `row: (r)`, `col: (c)` | `(r,c)` | intc |
| `vonmises_fisher(state, mu, kappa)` | `mu: (d)`, `kappa: ()` | `(d)` | float64 |
| `multivariate_normal(state, mean, cov)` | `mean: (d)`, `cov: (d,d)` | `(d)` | float64 |
| `multivariate_t(state, loc, shape, df)` | `loc: (d)`, `shape: (d,d)`, `df: ()` | `(d)` | float64 |
| `wishart(state, df, scale)` | `df: ()`, `scale: (d,d)` | `(d,d)` | float64 |
| `invwishart(state, df, scale)` | `df: ()`, `scale: (d,d)` | `(d,d)` | float64 |
| `matrix_normal(state, mean, rowcov, colcov)` | `mean: (r,c)`, `rowcov: (r,r)`, `colcov: (c,c)` | `(r,c)` | float64 |
| `matrix_t(state, mean, row_spread, col_spread, df)` | `mean: (r,c)`, `row_spread: (r,r)`, `col_spread: (c,c)`, `df: ()` | `(r,c)` | float64 |

All event dimensions are positive; von Mises-Fisher requires `d >= 2`.
Shared event dimensions must agree exactly. Empty batch axes are permitted;
empty event axes are rejected. Native C uses `n_rows`/`n_cols` for `r`/`c`.
Dirichlet-multinomial is absent because it has no existing native sampler.

Calls return `ArrayResult` with:

- `status`: zero when all parameter slices have been processed;
- `outputs['samples']`: broadcast batch shape followed by the sample event axes;
- `outputs['draw_status']`: native single-draw statuses, with the batch shape
  and native `intc` dtype. Zero means a successful draw.

**Check every draw status.** A processed batch can contain failed draws. Their
sample values and status codes come from the corresponding native family:
integer failures generally return zero counts, while real samplers can return
NaNs or zeros. No generic replacement value is imposed. Later slices still run.
No parameter-batched wrapper silently discards failures or retries a draw.

```python
import numpy as np

state = api.rng(12345)
alpha = np.array([[2., 3., 4.], [4., 3., 2.]])
# Five draws for each of two parameter vectors, using extra batch axes.
parameters = np.broadcast_to(alpha, (5, 2, 3))
result = api.multivariate_sampling.dirichlet(state, parameters)
assert result.outputs['samples'].shape == (5, 2, 3)
assert np.all(result.outputs['draw_status'] == 0)
np.testing.assert_allclose(result.outputs['samples'].sum(axis=-1), 1.)

# Integer counts retain their native type; a negative trial count fails one slice.
result = api.multivariate_sampling.multinomial(
    state, n=[5, -1, 7], p=[.2, .3, .5])
assert result.outputs['samples'].dtype == np.dtype(np.intc)
assert np.array_equal(result.outputs['draw_status'] == 0, [True, False, True])
assert np.array_equal(result.outputs['samples'].sum(axis=-1), [5, 0, 7])

# Each rectangular table is one event; two margin pairs define two draws.
result = api.multivariate_sampling.random_table(
    state, row=[[2, 3], [3, 2]], col=[1, 2, 2])
assert result.outputs['samples'].shape == (2, 2, 3)
assert np.all(result.outputs['draw_status'] == 0)
np.testing.assert_array_equal(result.outputs['samples'].sum(axis=-1), [[2, 3], [3, 2]])
```

## RNG order and failures

Use `api.rng(seed)` from the same loaded library instance. Its existing snapshot
and `set_state` facilities also apply. The facade passes that state to the
generated raw group `api.multivariate_sampling_batch`.

The leftmost batch index varies fastest, following Fortran storage order.
For example, batch shape `(2,3)` runs `(0,0)`, `(1,0)`, `(0,1)`, `(1,1)`,
`(0,2)`, `(1,2)`. Each slice calls the native single-draw procedure exactly once.
The final RNG state equals a sequence of those calls in that order, including
invalid draws. Invalid parameters usually do not advance state, but a numerical
generation failure can consume random numbers. No rollback is performed for
per-draw failures. Do not concurrently use one live stream from multiple threads.

Whole-call shape and integer-capacity guards finish before any draw. Rejection
preserves state and caller outputs. A valid empty batch validates serialized
state, skips numerical parameter checks and consumes no random numbers.

## Types, capacities and native behavior

Real parameters accept real numeric arrays and scalars, without booleans or
complex values. Integer inputs (`n`, category populations and table margins)
must have integer types, without floats or booleans, and fit C `int` before
conversion. Inputs may have arbitrary strides or byte order; private packing
does not mutate them.

Every event size and full packed array element count must fit C `int`, including
event products in empty batches. Each batch extent and their product must fit
C `int`. Combined Python event/batch rank is at most 15. Native bridges perform
matching shape and product checks before numerical calls.

Multinomial and multivariate-hypergeometric trial/draw counts have a whole-call
upper bound `INT_MAX-1`, matching their existing C interfaces. Each
hypergeometric population slice must also have sum of absolute values at most
`INT_MAX-1`; promotion before absolute value handles `INT_MIN` safely. These
checks precede all draws, so an excessive count in a later slice preserves the
entire state and all outputs. Negative counts within these arithmetic bounds
remain native per-draw invalid parameters. Table kernels retain their existing
bounded-margin checks and report invalid or excessive margins per draw.

Native distribution rules remain in force. In particular:

- Dirichlet concentrations must be finite and positive.
- Multinomial uses its native final-probability adjustment.
- Hypergeometric populations must be nonnegative and support the requested draw.
- Table margins must be nonnegative with equal totals at most `INT_MAX-1`;
  zero-total margins produce an all-zero table successfully.
- von Mises-Fisher needs finite unit directions and finite, strictly positive
  concentration; zero concentration is invalid.
- Multivariate normal and t support singular positive-semidefinite matrices.
  Positive infinite t degrees of freedom select the native normal limit.
- Wishart and inverse-Wishart require finite `df > d-1` and finite SPD scale.
- Matrix normal requires finite mean and SPD row/column covariances. Matrix t
  requires finite positive degrees of freedom and SPD row/column spreads.

## Caller buffers and C layout

Optional Python `out` is a dictionary containing `samples`, `draw_status`, or
both. Shapes must match exactly; dtypes must be native float64/intc as applicable.
Buffers must be aligned, writable, C- or Fortran-contiguous, and disjoint from
the original parameters, state and each other. Validation precedes drawing.
Call-level failures leave buffers untouched. Processed batches copy all native
sample values and per-draw statuses into the supplied buffers.

The [public header](../include/scifort_generated_multivariate_sampling_batch.h)
declares eleven stable symbols named `scifort_FAMILY_rvs_batch_f64` or `_i32`.
It exposes C scalars, explicit lengths, caller-owned arrays and serialized
`int64_t state[6]`; no descriptor crosses the ABI. Native event axes precede a
flattened final `nbatch` axis, all in column-major order. A table is stored at
`samples[i + n_rows*(j + n_cols*b)]` for row `i`, column `j`, batch slice `b`.
The raw Python group uses these same event-first shapes, without broadcasting.

All C pointers must designate valid, sufficiently sized storage, even for empty
calls; input, output, status and state buffers must not overlap. Null checks are
not provided by these explicit-shape adapters. Caller allocation is responsible
for byte capacity; element counts alone do not prove an arbitrary pointer valid.

| Call status | Meaning |
| ---: | --- |
| 0 | Every slice processed; inspect `draw_status` for numerical failures |
| 1 | Invalid dimensions, array shapes or element products |
| 2 | Unsafe trial/draw counts or population sums |
| 3 | Invalid serialized RNG state |

Python raises `TypeError`/`ValueError` for validation failures and `ValueError`
for nonzero call status. C/native callers receive status codes. The native
assumed-shape bridge takes an already constructed `rng_state`, so serialized
state status 3 belongs to the C adapter only.

See the [native bridge](../src/c_api/multivariate_sampling_batch_bridge.f90),
[reviewed shape contracts](multivariate_sampling_batch_bridge_shapes.md),
[manifest](../bindings/cabi_config/multivariate_sampling_batch.json),
[generated wrappers](../src/c_api/generated/multivariate_sampling_batch_generated.f90),
[Python tests](../bindings/python/tests/test_multivariate_sampling_batch.py) and
[native tests](../test/test_multivariate_sampling_batch_c_api.f90).
