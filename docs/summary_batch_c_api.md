# Batched distribution summaries

`api.summary` provides 28 batch-aware methods for existing summaries in twelve
multivariate families. Broadcasting these existing methods is a **SciFort
extension**. Numerical formulas and original native, C and Python methods are
unchanged. Univariate families currently lack the general mean/variance/skewness/
kurtosis/entropy routines needed for an equivalent all-family interface; this
batch does not claim that coverage.

```python
import numpy as np

# api is an existing scifort.Scifort shared-library instance.
alpha = np.array([[[1., 2., 3.]], [[2., 3., 4.]]])
counts = [4, 8, 12]
means = api.summary.dirichlet_multinomial_mean(alpha=alpha, n=counts)
assert means.outputs['value'].shape == (2, 3, 3)

out = np.empty((2, 3, 3, 3))
covariance = api.summary.dirichlet_multinomial_cov(
    alpha=alpha, n=counts, out={'value': out})
assert covariance.outputs['value'] is out

# Undefined components retain native NaNs, independently where specified.
pair = api.summary.normal_inverse_gamma_var(a=[1.5, 3.], b=2.)
assert np.isnan(pair.outputs['var_s2'][0])
assert pair.outputs['var_s2'][1] == 1.

# Matrix parameters also keep their event axes last.
scales = np.array([[[[2., .3], [.3, 1.]]], [[[1., -.2], [-.2, 3.]]]])
moments = api.summary.wishart_mean(df=[4., 7., 11.], scale=scales)
assert moments.outputs['value'].shape == (2, 3, 2, 2)

entropy = api.summary.matrix_normal_entropy(
    rowcov=scales, colcov=np.stack([np.eye(3), 2.*np.eye(3), 4.*np.eye(3)]))
assert entropy.outputs['value'].shape == (2, 3)
```

## Methods and event dimensions

All parameters are keyword-only. Vector parameters have shape
`batch_shape + (event_size,)`; matrix parameters have
`batch_shape + (rows,columns)`; scalar parameters have `batch_shape`. Leading
batch shapes broadcast. Outputs have the broadcast batch axes followed by
their event axes. A single vector parameter therefore returns a single vector,
matrix or zero-dimensional entropy array, wrapped in `ArrayResult`.

| Family | Methods after `api.summary.` | Inputs | Output event shape |
| --- | --- | --- | --- |
| Dirichlet | `dirichlet_mean`, `dirichlet_var` | `alpha(...,k)` | `(k)` |
| Dirichlet | `dirichlet_cov` | `alpha(...,k)` | `(k,k)` |
| Dirichlet | `dirichlet_entropy` | `alpha(...,k)` | scalar |
| Multinomial | `multinomial_mean`, `multinomial_cov`, `multinomial_entropy` | `n(...)`, `p(...,k)` | `(k)`, `(k,k)`, scalar |
| Dirichlet-multinomial | `dirichlet_multinomial_mean`, `dirichlet_multinomial_var`, `dirichlet_multinomial_cov` | `alpha(...,k)`, `n(...)` | `(k)`, `(k)`, `(k,k)` |
| Multivariate hypergeometric | `multivariate_hypergeom_mean`, `multivariate_hypergeom_var`, `multivariate_hypergeom_cov` | `m(...,k)`, `n(...)` | `(k)`, `(k)`, `(k,k)` |
| Fixed-margin random table | `random_table_mean` | `row(...,n_rows)`, `col(...,n_cols)` | `(n_rows,n_cols)` |
| von Mises-Fisher | `vonmises_fisher_entropy` | `mu(...,d)`, `kappa(...)` | scalar |
| Normal-inverse-gamma | `normal_inverse_gamma_mean`, `normal_inverse_gamma_var` | `mu(...)`, `lmbda(...)`, `a(...)`, `b(...)` | two scalar outputs |
| Wishart | `wishart_mean`, `wishart_mode`, `wishart_var` | `df(...)`, `scale(...,p,p)` | `(p,p)` |
| Wishart | `wishart_entropy` | `df(...)`, `scale(...,p,p)` | scalar |
| Inverse-Wishart | `invwishart_mean`, `invwishart_mode`, `invwishart_var` | `df(...)`, `scale(...,p,p)` | `(p,p)` |
| Inverse-Wishart | `invwishart_entropy` | `df(...)`, `scale(...,p,p)` | scalar |
| Matrix-normal | `matrix_normal_entropy` | `rowcov(...,m,m)`, `colcov(...,n,n)` | scalar |
| Multivariate normal | `multivariate_normal_entropy` | `mean(...,d)`, `cov(...,d,d)` | scalar |
| Multivariate Student t | `multivariate_t_entropy` | `loc(...,d)`, `shape(...,d,d)`, `df(...)` | scalar |

Category counts, covariance dimensions and both table dimensions must be positive; the direction
dimension must be at least two. Input and output ranks, including event axes,
must not exceed fifteen. Empty batch axes are permitted, but empty event axes
are rejected even in an empty batch. Each event element count and each complete
packed array count must fit C `int`, including covariance event sizes in empty
batches.

Every method returns `ArrayResult(status, outputs)`. Output key `value` holds
every unpaired method's result; the paired means use `mean_x`, `mean_s2`
and the paired variances use `var_x`, `var_s2`. These are all NumPy float64
arrays. High-level call errors raise exceptions; a successful call has status
zero even when native numerical validation returns NaNs. NaNs in one column
do not prevent evaluation of later columns.

Normal-inverse-gamma defaults remain `mu=0`, `lmbda=1`, `a=1`, `b=1`.
Its means are both NaN for invalid parameters or `a<=1`. Variance of the first
component exists for `a>1`, and variance of the variance component for `a>2`;
undefined components remain NaN independently. The default shape thus does not
give finite moments. Student t entropy defaults to `df=1`; all its location and
shape arrays are required. Other methods require all model parameters explicitly.
These batch methods require covariance matrices and mean/location vectors even
where the original native procedure permits omission. Supply zero vectors and
identity matrices to request those native defaults; both covariance dimensions
of matrix-normal entropy remain explicit. The original optional-argument APIs
are unchanged.

## Parameter and numerical contracts

The batch adapters call the existing vector or paired-scalar native routines
once per parameter column. Their validation, support and numerical limits
remain applicable. In particular:

- Dirichlet concentrations are finite and positive. Intermediate concentration
  sums and moment products retain the existing finite-range limits.
- Multinomial probabilities retain the native final-entry adjustment.
- Integer parameters require integer arrays/scalars fitting C `int`;
  floating-point counts and booleans are rejected without rounding.
- Multinomial and multivariate-hypergeometric `n` retain the existing C-interface
  upper limit `INT_MAX-1`. Hypergeometric population columns must also satisfy
  `sum(abs(int64(m))) <= INT_MAX-1`. These arithmetic checks cover the whole
  batch before evaluation. Negative or inconsistent numerical parameters
  otherwise retain the native NaN behavior.
- Random-table margins must be nonnegative with equal totals no greater than
  `INT_MAX-1`; invalid margins and a zero total return native NaNs.
- von Mises-Fisher directions retain the native finite unit-norm tolerance
  of `1.1e-5`; concentration must be finite and strictly positive. Zero
  concentration remains invalid in this API.
- Multinomial entropy retains its native count-dependent loop and can be
  expensive for large counts. Batching does not change that algorithm.
- Wishart and inverse-Wishart require finite `df > p-1` and finite symmetric
  positive-definite scale matrices. Wishart mode is NaN for `df < p+1` and zero
  at `df = p+1`. Inverse-Wishart mean requires `df > p+1`, and its entrywise
  variance requires `df > p+3`. Undefined summaries are NaN. Variance outputs
  contain entrywise variances, not a fourth-order covariance tensor.
- Matrix-normal entropy requires two finite positive-definite covariance
  matrices; singular matrices return NaN. Factorizations use lower triangles.
- Multivariate normal/Student t entropy accepts finite positive-semidefinite
  matrices, including rank deficiency. Every matrix entry and mean/location
  component must be finite, even though lower triangles define symmetry and
  vector values do not otherwise enter the entropy formula. The normal entropy
  uses numerical rank and the pseudo-determinant. Finite-df Student t retains
  the native ambient-dimension entropy convention, including for singular
  shapes. This differs from substituting numerical rank into that formula.
  Student t requires `df > 0`; positive infinity delegates to normal entropy.
  The existing large-df expansion and PSD cutoff are unchanged.
- Matrix summaries preserve all supplied entries when a native moment formula
  reads them. The facade does not symmetrize inputs. Supply full symmetric
  Wishart/inverse-Wishart scale matrices rather than a triangular placeholder.

Entropy values use native natural-log units (nats); Dirichlet and
von Mises-Fisher entropy are differential entropies, and multinomial entropy
is discrete.

Batching is deterministic and performs no concurrent evaluation. Numerical
formulas, stopping rules and parameter domains are not broadened.

## Output storage and error behavior

Inputs may be strided, read-only, nonnative byte order, or aliased with other
inputs; the facade copies them to disjoint native buffers. Optional `out` is a
dictionary mapping any subset of the reviewed output names to caller arrays.
Each supplied array must have the exact logical output shape, native float64
dtype, aligned writable storage and contiguous C or Fortran layout. Outputs
must not overlap each other or original input storage. Validation occurs before
conversion can hide an alias. On call-level errors, supplied outputs are
unchanged. Native numerical NaNs are successful results and are copied to them.

## Native and C shapes

The [native bridge](../src/c_api/summary_batch_bridge.f90) takes event vectors
as `(event_size,nbatch)` matrices and scalar parameters as `(nbatch)` vectors.
Vector outputs use `(event_size,nbatch)`, covariance and table outputs use
`(first_event_size,second_event_size,nbatch)`, and scalar outputs use `(nbatch)`.
The declaration comments and structured dimensions generate the
[reviewed shape table](summary_batch_bridge_shapes.md).

The [matrix-family bridge](../src/c_api/matrix_summary_batch_bridge.f90) uses
`(p,p,nbatch)` scale matrices, `(m,m,nbatch)` row covariances and
`(n,n,nbatch)` column covariances, with vectors `(d,nbatch)` and matching
covariance/shape arrays `(d,d,nbatch)`. All arguments share the final batch
extent; the native/C layer does no broadcasting. Its declarations generate a
separate [matrix-family shape table](matrix_summary_batch_bridge_shapes.md).

The [generated wrappers](../src/c_api/generated/summary_batch_generated.f90)
use interoperable explicit-shape arrays, declared in
[scifort_generated_summary_batch.h](../include/scifort_generated_summary_batch.h).
The [matrix-family wrappers](../src/c_api/generated/matrix_summary_batch_generated.f90)
use the same convention and are declared in
[scifort_generated_matrix_summary_batch.h](../include/scifort_generated_matrix_summary_batch.h).
For example:

```c
void scifort_dirichlet_cov_batch_f64(int k, int nbatch,
    const double *alpha, double *value, int *status);

void scifort_wishart_mean_batch_f64(int p, int nbatch,
    const double *df, const double *scale, double *value, int *status);
```

All pointers must be valid, aligned, correctly sized and disjoint, including
empty arrays. Buffers are caller-owned, contiguous and column-major. Dimension
arguments precede parameter arrays and outputs. Existing scalar/vector C
symbols remain unchanged. Batch status 0 means processed, 1 means invalid
shapes/products, and 2 means unsafe native integer arithmetic. All batch-level
guards finish before writing any output. Empty batches validate event sizes
and storage dimensions but perform no numerical evaluations.

Raw `api.summary_batch` methods expose those packed shapes and return
`ArrayResult`, supporting their existing output-dictionary convention. The
high-level facade moves event axes to the end after one C call. No Fortran
descriptor crosses the C boundary.

Matrix-family methods use statuses 0 and 1; status 2 remains specific to the
earlier integer-arithmetic guards. Each matrix slice is contiguous in the C
layout: `scale[i + p*j + p*p*b]` represents native `scale(i+1,j+1,b+1)`.
Python callers use `scale[b,i,j]`, with any broadcast batch axes before `i,j`.
