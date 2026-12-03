# Batched distribution summaries

`api.summary` provides 17 batch-aware methods for existing summaries in seven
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
```

## Methods and event dimensions

All parameters are keyword-only. Vector parameters have shape
`batch_shape + (event_size,)`; scalar parameters have `batch_shape`. Leading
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

Category counts and both table dimensions must be positive; the direction
dimension must be at least two. Input and output ranks, including event axes,
must not exceed fifteen. Empty batch axes are permitted, but empty event axes
are rejected even in an empty batch. Each event element count and each complete
packed array count must fit C `int`, including covariance event sizes in empty
batches.

Every method returns `ArrayResult(status, outputs)`. Output key `value` holds
the first fifteen methods' result; the paired means use `mean_x`, `mean_s2`
and the paired variances use `var_x`, `var_s2`. These are all NumPy float64
arrays. High-level call errors raise exceptions; a successful call has status
zero even when native numerical validation returns NaNs. NaNs in one column
do not prevent evaluation of later columns.

Normal-inverse-gamma defaults remain `mu=0`, `lmbda=1`, `a=1`, `b=1`.
Its means are both NaN for invalid parameters or `a<=1`. Variance of the first
component exists for `a>1`, and variance of the variance component for `a>2`;
undefined components remain NaN independently. The default shape thus does not
give finite moments. Other methods require all model parameters explicitly.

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

The [generated wrappers](../src/c_api/generated/summary_batch_generated.f90)
use interoperable explicit-shape arrays, declared in
[scifort_generated_summary_batch.h](../include/scifort_generated_summary_batch.h).
For example:

```c
void scifort_dirichlet_cov_batch_f64(int k, int nbatch,
    const double *alpha, double *value, int *status);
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
