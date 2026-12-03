# Axis-aware censored likelihoods

All 109 continuous censored families have axis-aware log-likelihood and NNLF
interfaces: 218 C symbols, 218 raw Python methods in `api.censored_nd`, and
218 shaped methods in `api.censored`. Axis reduction is a **SciFort extension**.
Each slice uses the existing native censored vector adapter, including its
endpoint, tail, support and validation rules. Existing vector APIs are unchanged.

```python
import numpy as np

# api is an existing scifort.Scifort shared-library instance.
exact = np.array([[0.2, 0.4, 0.7], [0.3, 0.5, 0.6]])
left = np.array([[0.1], [0.15]])
interval = np.array([[[0.3, 0.5], [0.7, 0.9]],
                     [[0.4, 0.6], [0.8, 1.0]]])
result = api.censored.normal_nnlf_nd(
    exact, left=left, interval=interval, axis=1, keepdims=True)
values = result.outputs['values']  # shape (2, 1)

# Omitted groups are empty with matching retained dimensions.
right_only = api.censored.gamma_loglikelihood_nd(
    a=2.0, right=np.array([[1.2, 1.5], [1.3, 1.6]]), axis=1)

out = np.empty(2)
result = api.censored.normal_nnlf_nd(exact, left=left, axis=-1, out=out)
assert result.outputs['values'] is out
```

## Shapes and reduction semantics

`FAMILY_loglikelihood_nd` and `FAMILY_nnlf_nd` retain the existing censored
facade's keyword-only model parameters, aliases and defaults. `uncensored`
defaults to `None`; `left`, `right` and `interval` are optional keyword inputs.
Model parameters are shared scalars, without broadcasting or per-slice models.

Exact, left-censored and right-censored samples have rank 1-15. Intervals have
shape `sample_shape + (2,)`, with lower and upper endpoints paired on the final
axis. This endpoint axis is not a sample axis. All supplied groups have the
same sample rank. Integer, floating, nonnative-endian and noncontiguous inputs
are packed to binary64; boolean, complex, string and object arrays are rejected.

`axis=None` reduces every element in each group, allowing independently shaped
groups of the same sample rank. An integer axis uses NumPy zero-based or negative
indexing. Every supplied group must then have identical retained extents; its
extent along the reduced axis may differ. There is no broadcasting. Axis tuples
and boolean axes are rejected. `keepdims` must be boolean and retains singleton
sample axes. When all groups are omitted, the sample rank defaults to one.

Missing groups are synthesized with zero observations and matching retained
extents. Explicitly supplied empty arrays must still satisfy the shape rules.
For rank-one samples, `interval=[]` is accepted as `(0,2)` as in the vector API.
Empty retained dimensions produce no output values. Empty reduced slices still
call the vector adapter, preserving its parameter checks and signed empty zeros
(+0 for log-likelihood, -0 for NNLF).

Results are `ArrayResult(status, outputs)`. `outputs['values']` has the retained
shape; an all-elements result without keepdims is a zero-dimensional ndarray.
`rank_out` is the meaningful result rank. `out_shape` has the input sample rank,
with leading result extents followed by zeros. Column-major slice order and
native summation order are preserved.

## Buffers and errors

`out`, when supplied, is a native float64 ndarray of the exact result shape,
aligned, writable and Fortran-contiguous. Returned `values` is that same object.
It must not overlap any original exact, censoring-limit or interval array.
These checks precede packing, including checks against the whole interval
buffer. Read-only inputs may overlap each other: the wrapper copies all five
real buffers into separate C storage after checking output aliases.

Input extents, individual group counts, retained output counts and the sum of
per-slice observation counts must fit C int/default Fortran integer. Intervals
count once, rather than counting both endpoints. Products and sums are checked
before packing/allocation or native stride construction. Shape, dtype, axis,
range and buffer errors raise Python exceptions before C.

A nonzero native status raises `ValueError` in the shaped facade. Native
numerical NaNs/infinities remain successful results when the vector adapter
permits them. Exact/left/right nonfinite values and invalid interval pairs
retain the existing vector adapter's validation errors; interval infinite
endpoints and equal endpoints retain its established mathematical meaning.
On an evaluation failure, native result values are set to NaN, including any
previously evaluated slices. A supplied `out` can therefore be modified before
an exception. Raw outputs must not be used after a nonzero status.

## Raw C and Python contract

Symbols are `scifort_FAMILY_censored_loglikelihood_reduce_f64` and
`scifort_FAMILY_censored_nnlf_reduce_f64`. The generated
[header](../include/scifort_generated_censored_nd.h) and
[shape tables](censored_nd_bridge_shapes.md) describe every entry point.

The C argument order is:

```text
nu, nl, nr, ni, ndim, nout,
uncensored, left, right, lower, upper,
dims_u, dims_l, dims_r, dims_i,
family model parameters, axis, keepdims,
values, out_shape, rank_out, status
```

Counts/rank/options are C int values; observations, bounds and results are
binary64 buffers. All arrays are contiguous, column-major and disjoint. All
pointers must be valid and non-NULL, including empty buffers and scalar outputs.
`lower` and `upper` both have length `ni` and use `dims_i`; the other lengths
and shapes are independent. Shape vectors and `out_shape` have `ndim` entries.
Require `1<=ndim<=15`. Each group shape product equals its count. `nout` is the
exact retained product, or one when `axis=0`. C axes are zero for all elements
or one-based sample axes; keepdims is 0 or 1.

Status 0 means evaluated, 1 means a shape/count/overflow failure, and 2 means
an invalid option or a rejection by the existing data/parameter validation.
Generated negative-length guards return status 1 without changing output;
native shape/evaluation errors may change output. Empty retained results do
not evaluate model parameters, because there are no slices.

Raw Python methods use native parameter names (including `mu_shape`, `nu_shape`
and `k` where applicable), accept flat buffers and the four shape vectors,
and return `ArrayResult` without converting statuses to exceptions. They
perform no axis normalization or output reshaping. Use the shaped facade for
the existing public parameter aliases and NumPy conventions.
