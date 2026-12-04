# Batched vector and matrix densities

`api.density` includes twelve matrix/vector PDF/log-PDF methods across six existing
families. Independent parameter broadcasting is a **SciFort extension**. Each
slice calls an existing native procedure; numerical formulas, original APIs and
existing C symbols are unchanged.

Twelve additional [simplex, count, table and directional methods](categorical_density_batch_c_api.md)
bring `api.density` to 24 methods across twelve families. This page describes
the original six matrix/vector families; the linked page documents the new
methods' distinct count semantics, Dirichlet point lengths and integer guards.

```python
import numpy as np

# api is an existing scifort.Scifort shared-library instance.
points = np.array([[[0., 0.]], [[1., 2.]]])
means = np.array([[0., 0.], [1., 1.], [2., 2.]])
out = np.empty((2, 3))
result = api.density.multivariate_normal_logpdf(
    x=points, mean=means, cov=np.eye(2), out={'value': out})
assert result.outputs['value'] is out
assert out.shape == (2, 3)

# A rectangular matrix is one event, not two batch axes.
matrices = np.arange(12.).reshape(2, 1, 2, 3)/10.
result = api.density.matrix_normal_pdf(
    x=matrices, mean=np.zeros((2, 3)), rowcov=np.eye(2),
    colcov=np.stack([np.eye(3), 2.*np.eye(3), 4.*np.eye(3)]))
assert result.outputs['value'].shape == (2, 3)

# Boolean options may vary across the batch.
result = api.density.multivariate_normal_pdf(
    x=[0., 0.], mean=[0., 0.], cov=np.diag([1., 0.]),
    allow_singular=[False, True])
assert np.isnan(result.outputs['value'][0])
assert np.isfinite(result.outputs['value'][1])
```

## Methods and shapes

All arguments are keyword-only. Each input has leading batch axes followed by
the event axes listed below. Scalar parameters and Boolean options have only
batch axes. Leading batch shapes broadcast using NumPy rules. Every method
returns `ArrayResult(status, outputs)` with `outputs['value']` shaped like that
broadcast batch. A single point and single model return a zero-dimensional
NumPy array; PDF outputs are densities and log-PDF outputs use natural logarithms.

| Family | Methods after `api.density.` | Event shapes | Scalar parameters/options |
| --- | --- | --- | --- |
| Wishart | `wishart_pdf`, `wishart_logpdf` | `x(p,p)`, `scale(p,p)` | required `df` |
| Inverse-Wishart | `invwishart_pdf`, `invwishart_logpdf` | `x(p,p)`, `scale(p,p)` | required `df` |
| Matrix-normal | `matrix_normal_pdf`, `matrix_normal_logpdf` | `x(m,n)`, `mean(m,n)`, `rowcov(m,m)`, `colcov(n,n)` | none |
| Matrix t | `matrix_t_pdf`, `matrix_t_logpdf` | `x(m,n)`, `mean(m,n)`, `row_spread(m,m)`, `col_spread(n,n)` | `df=1` |
| Multivariate normal | `multivariate_normal_pdf`, `multivariate_normal_logpdf` | `x(d)`, `mean(d)`, `cov(d,d)` | `allow_singular=False` |
| Multivariate Student t | `multivariate_t_pdf`, `multivariate_t_logpdf` | `x(d)`, `loc(d)`, `shape(d,d)` | `df=1`; PDF alone has `allow_singular=False` |

All event dimensions are positive. Empty batch axes are allowed, with no
numerical evaluations. Empty event axes are rejected even in an empty batch.
Each input event count, complete packed array count, batch extent and batch
count must fit C `int`. Total rank, including batch and event axes, is at most
fifteen. Rectangular matrix dimensions need not agree; repeated dimension names
must agree exactly.

Mean/location and covariance/spread arrays are required here even where an
original native routine permits omission. Supply zero means and identity
matrices to request those defaults. Existing optional-argument APIs remain
available. Python uses lowercase `x`, as in the existing SciFort wrappers;
SciPy's matrix-normal method calls this parameter `X`.

## Numerical behavior

- Wishart and inverse-Wishart require finite `df > p-1`, and finite symmetric
  positive-definite evaluation and scale matrices. Outside these native domains,
  the result is NaN. Supply full matrices: Wishart's trace solve reads the full
  evaluation matrix, while factorizations use lower triangles. The facade does
  not symmetrize any input.
- Matrix-normal requires finite rectangular evaluation/mean matrices and finite
  positive-definite row/column covariances. Matrix t likewise requires finite
  matrices and positive-definite spreads, with finite `df > 0`. Positive infinity
  is invalid for matrix t. Factors use lower triangles.
- Multivariate normal requires finite means and finite positive-semidefinite
  covariance matrices. Lower triangles define symmetry; nonfinite entries in
  either triangle remain invalid. Singular covariances require
  `allow_singular=True`. Native PSD cutoff, numerical rank, support testing,
  NaN/infinity behavior and tail underflow are retained.
- Multivariate Student t requires finite locations and finite PSD shape matrices,
  with `df > 0`. Positive infinity delegates to the native multivariate normal
  path. PDF requires explicit opt-in for singular shapes, while log-PDF permits
  singular shapes without an option. These different native rules are retained:
  **do not assume that log-PDF is the logarithm of the default PDF for singular
  shapes**. Finite-df native log density retains its ambient-dimension
  pseudo-determinant convention and does not add a normal-style subspace support
  test. Normal delegation at infinite df retains the normal support rule.

Scalar numerical errors retain native NaNs or infinities at the affected slices;
later slices are still evaluated. A numerical NaN is a successful processed
result, with status zero. No new approximations, normalization or parameter
validation are inserted into the numerical functions.

Python `allow_singular` accepts Boolean scalars/arrays only. Integer 0/1 values
belong to the raw C interface and are rejected by this high-level Boolean API.
Other model parameters must be real numeric arrays/scalars; Boolean and complex
values are rejected. Strided, read-only and nonnative-byte-order inputs are copied
to native, column-major buffers before the C call.

## Output storage and failures

Optional `out` is a dictionary with key `value`. Its array must have the exact
broadcast batch shape, native float64 dtype, aligned writable storage, and
contiguous C or Fortran layout. Output storage must not overlap original inputs,
including Boolean views that would otherwise be hidden by conversion to C int.
Inputs may overlap one another because they are packed into separate buffers.
Call-level errors raise exceptions and leave supplied outputs unchanged;
successful native numerical NaNs are copied to them.

## Native and C layouts

The [native bridge](../src/c_api/density_batch_bridge.f90) appends a shared
`nbatch` axis to every argument: vectors use `(d,nbatch)`, matrix events use
`(rows,columns,nbatch)`, and scalar parameters, flags and results use `(nbatch)`.
Every dummy has a trailing shape/purpose comment, with dimension definitions,
minimum sizes, empty-batch rules and element-count limits documented above it.
These reviewed contracts generate the [shape table](density_batch_bridge_shapes.md).

The [generated C wrappers](../src/c_api/generated/density_batch_generated.f90)
use explicit-shape interoperable arrays and caller-owned storage; declarations
are in [scifort_generated_density_batch.h](../include/scifort_generated_density_batch.h).
For example:

```c
void scifort_matrix_normal_logpdf_batch_f64(int m, int n, int nbatch,
    const double *x, const double *mean, const double *rowcov,
    const double *colcov, double *value, int *status);

void scifort_multivariate_normal_pdf_batch_f64(int d, int nbatch,
    const double *x, const double *mean, const double *cov,
    const int *allow_singular, double *value, int *status);
```

Matrices are column-major: `x[i + m*j + m*n*b]` corresponds to native
`x(i+1,j+1,b+1)`. Python accepts `x[...,i,j]` with batch axes first, and performs
that packing automatically. The native/C layer does not broadcast or infer
lengths. Dimension arguments precede arrays; array order follows the native
procedure. All pointers must be valid, aligned, correctly sized, nonnull and
disjoint, including for empty arrays. No Fortran descriptor crosses the boundary.

Status 0 means processed, 1 means invalid shapes/products, and 2 means an invalid
singular flag. Flags must be 0 or 1. Shape/product and flag guards validate the
whole batch before any output is assigned. Empty batches still validate shapes
and event capacities, but have no parameter/flag elements to evaluate. Raw
`api.density_batch` methods expose these packed shapes, with the existing
`ArrayResult` and output-dictionary conventions.
