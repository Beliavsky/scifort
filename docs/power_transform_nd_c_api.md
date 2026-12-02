# Multidimensional power-transform likelihoods

`api.power_transform.boxcox_llf_nd` and `yeojohnson_llf_nd` reduce arrays of
rank 1 through 15 over one axis or all elements. They retain the existing
[vector, column, grid and fitting methods](power_transform_c_api.md) and call
the same native likelihood kernels. No numerical algorithm is changed.

```python
import numpy as np

data = np.arange(1., 25.).reshape(2, 3, 4)
result = api.power_transform.boxcox_llf_nd(data, 0.5, axis=1, keepdims=True)
if result.status == 0:
    values = result.outputs["values"]  # shape (2, 1, 4)
```

## Python shapes and memory

Both methods accept `(data, lmbda, axis=None, keepdims=False, nan_policy=0,
*, out=None)`. Axis follows NumPy conventions: `None` reduces all elements;
integer axes start at zero and negative axes count from the end. Axis tuples
are unsupported. `keepdims` must be boolean. Dropped axes disappear; retained
reduced axes have extent one. An all-elements reduction without keepdims
returns a zero-dimensional ndarray in `outputs["values"]`.

Inputs must be real numeric arrays of rank 1 through 15. Scalar, boolean,
complex and text inputs are rejected. Strided, read-only, C-order and
nonnative-endian arrays are packed into native binary64 Fortran element order.
Each extent, input element count and result element count must fit C int;
counts are checked before packing or allocating outputs.

Optional `out` is an ndarray rather than a dictionary. It must have exactly
the result shape and native float64 dtype, and be aligned, writable and
Fortran-contiguous. Successful calls return that same object as `values`.
Overlap with the original input is rejected before packing, so a copy cannot
hide an alias. Python type/shape errors raise exceptions before entering C.

## Flat C buffers

The [header](../include/scifort_generated_power_transform_nd.h) declares
`scifort_boxcox_llf_reduce_f64` and `scifort_yeojohnson_llf_reduce_f64`.
Their shared argument order is:

```text
n, r, k, flat, dims, lmbda, axis, keepdims, nan_policy,
values, out_shape, rank_out, status
```

| Argument | Contract |
| --- | --- |
| `n`, `flat` | Nonnegative input count and length-n binary64 buffer in Fortran element order. |
| `r`, `dims` | Rank in [1,15] and length-r C-int vector of nonnegative extents; their product equals n. |
| `k`, `values` | Exact nonnegative result count and length-k caller-owned binary64 buffer. |
| `axis` | 0 reduces all elements; otherwise a one-based dimension in [1,r]. |
| `keepdims` | 0 drops reduced dimensions; 1 replaces their extents by one. |
| `out_shape` | Length-r C-int buffer; leading rank_out entries give the result shape, followed by zeros. |
| `rank_out` | Result rank; zero means a scalar result with k=1. |

One-axis k equals the product of the unreduced extents, including the scalar
empty product of one. All-elements k is always one. Keepdims does not change
k. Products are checked before multiplication or stride construction, including
retained products when an input extent is zero. Negative extents are invalid
even if another extent is zero. All extents and counts must fit both the C
and native integer kinds accepted by the generated adapters.

All arrays must be contiguous and nonoverlapping. Every pointer must be valid
and non-NULL, including dummy array storage for zero lengths. Scalar output
pointers must always be valid. Explicit-shape C adapters cannot check pointers
or independently verify the caller's allocated buffer capacities.

## Empty arrays, status and numerical behavior

An empty reduction slice gives NaN; an empty unreduced dimension gives an
empty result. For example, shape (0,3) reduced over C axis 1 gives three NaNs;
reduced over C axis 2 it gives no values. Reducing all elements gives one NaN.

| Status | Meaning |
| ---: | --- |
| 0 | Valid call; numerical NaNs and infinities are legitimate results. |
| 1 | Invalid rank, extent, shape product, count, capacity or integer overflow. |
| 2 | Invalid axis, keepdims or NaN-policy ID, or rejected NaNs. |

All outputs other than status are undefined on failure. NaN policy 0 propagates
within each slice; 1 omits NaN observations independently in each slice; 2
rejects any NaN in the input before computing outputs. IDs are validated even
for empty results. Infinities are not omitted.

Native [numerical conventions](power_transform_c_api.md#status-and-nan-policies)
apply, including empty/all-omitted NaNs and infinite likelihood for finite
singleton samples of valid support. SciPy 1.15.3 can return a large finite
Box-Cox singleton likelihood from its log-variance calculation instead. A NaN
power gives NaN for Box-Cox and negative infinity for Yeo-Johnson in SciFort.
These wrappers preserve those native contracts.

## Shape documentation and provenance

The [generated shape tables](power_transform_nd_bridge_shapes.md) verify flat
array lengths against the two public structured contracts. The rank, product,
axis-dependent capacity and empty-array rules above are separately checked in
the bridge; they are not inferred from arbitrary prose by the generator.
All 14 array declarations across five public/private bridge procedures have
shape comments and dimension definitions.

The NumPy facade is now generated from reviewed reduction-role metadata; the
public `PowerTransforms` class remains for compatibility. See the
[generator policy guide](../tools/cabi_generator/README.md#opt-in-multidimensional-reduction-facades).

The index adapter adapts SciFort's existing MIT rank-reduction indexing to
flat buffers. Existing kernels and native APIs remain unchanged; no external
implementation or new dependency was imported. See
[provenance](../CODE_PROVENANCE.md) and the focused verification record in the
[Python binding guide](../bindings/python/README.md).
