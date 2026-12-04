# Batched simplex, count, table and directional densities

Twelve additional `api.density` methods cover Dirichlet, multinomial,
Dirichlet-multinomial, multivariate hypergeometric, fixed-margin random tables
and von Mises-Fisher. Together with the
[matrix/vector methods](density_batch_c_api.md), this gives 24 methods across
twelve families. Independent parameter broadcasting is a **SciFort extension**;
the existing numerical routines and original native/C/Python methods are unchanged.

```python
import numpy as np

# api is an existing scifort.Scifort shared-library instance.
# Dirichlet also accepts shortened simplex points: the last component is inferred.
points = np.array([[[.2, .3]], [[.3, .4]]])
alpha = np.array([[1., 2., 3.], [2., 3., 4.], [3., 4., 5.]])
values = api.density.dirichlet_logpdf(x=points, alpha=alpha)
assert values.outputs['value'].shape == (2, 3)

counts = np.array([[[1., 2., 2.]], [[2., 1., 2.]]])
probabilities = np.array([[.2, .3, .5], [.3, .2, .5]])
out = np.empty((2, 2))
values = api.density.multinomial_pmf(
    x=counts, n=5, p=probabilities, out={'value': out})
assert values.outputs['value'] is out

tables = np.array([[[1, 1, 0], [0, 1, 2]], [[0, 1, 1], [1, 1, 1]]])
values = api.density.random_table_logpmf(
    x=tables, row=[2, 3], col=[1, 2, 2])
assert values.outputs['value'].shape == (2,)
```

## Methods and event dimensions

Every argument is keyword-only and required. Inputs have leading batch axes
followed by the event axes below; scalar parameters have only batch axes.
Leading shapes broadcast. Each method returns `ArrayResult` with output key
`value`, a native float64 array shaped like the broadcast batch. A single model
and point return a zero-dimensional array. Logarithmic methods use natural logs.

| Family | Methods after `api.density.` | Input event shapes | Scalar parameters |
| --- | --- | --- | --- |
| Dirichlet | `dirichlet_pdf`, `dirichlet_logpdf` | `x(m)`, `alpha(k)`; `m=k` or `m=k-1` | none |
| Multinomial | `multinomial_pmf`, `multinomial_logpmf` | `x(k)`, `p(k)` | integer `n` |
| Dirichlet-multinomial | `dirichlet_multinomial_pmf`, `dirichlet_multinomial_logpmf` | `x(k)`, `alpha(k)` | integer `n` |
| Multivariate hypergeometric | `multivariate_hypergeom_pmf`, `multivariate_hypergeom_logpmf` | integer `x(k)`, integer `m(k)` | integer `n` |
| Fixed-margin table | `random_table_pmf`, `random_table_logpmf` | integer `x(n_rows,n_cols)`, integer `row(n_rows)`, integer `col(n_cols)` | none |
| von Mises-Fisher | `vonmises_fisher_pdf`, `vonmises_fisher_logpdf` | `x(d)`, `mu(d)` | real `kappa` |

Category counts, point lengths and table dimensions are positive; `d>=2`.
Shortened Dirichlet points require `k>=2`. Empty batch axes are permitted,
but empty event axes are rejected even for empty batches. Each event element
count, complete packed array count, batch extent and batch count must fit C
`int`. Total input/output rank, including batch and event axes, is at most fifteen.

Integer arguments require integer arrays/scalars fitting C `int`; floating-point
integers, Booleans and out-of-range values are rejected without rounding.
Multinomial and Dirichlet-multinomial `x` are **real** arguments in the native API:
integer-valued real counts are accepted, and fractional/nonfinite counts follow
the native numerical rules below. Other real arguments accept real numeric data,
including integer arrays, and reject Boolean and complex data.

## Numerical rules and integer guards

- Dirichlet concentrations are finite and positive. Full points have `k`
  components; shortened points have `k-1`, with the last component inferred as
  `1-sum(x)`. Components must be finite and in `[0,1]`, and the full sum must
  be within `1e-9` of one. A zero component with its concentration below one
  returns native NaN. Invalid point/concentration values return NaN, while an
  unsupported point length is a call-level shape error. Existing concentration
  sum, gamma-function and finite-range limits remain applicable.
- Multinomial uses the existing final-probability adjustment. Invalid model
  parameters or negative `n` return NaN. Negative, fractional, nonfinite or
  wrong-sum counts give zero mass / negative-infinite log mass.
- Dirichlet-multinomial requires finite positive concentrations. Invalid model
  parameters, negative `n`, or negative/fractional/nonfinite counts return NaN.
  Valid nonnegative integer-valued counts with a sum different from `n` give
  zero mass / negative-infinite log mass.
- These three count families retain the existing C-interface bound
  `n<=INT_MAX-1`: multinomial, Dirichlet-multinomial and multivariate
  hypergeometric. Negative `n` within C `int` retains native NaN behavior.
  A count exceeding the upper ABI bound is a call-level error, not a numerical
  NaN. The Dirichlet-multinomial bound is retained for C-interface consistency.
- Multivariate hypergeometric also requires, for each packed `x` and `m`
  column, `sum(abs(int64(column)))<=INT_MAX-1`. Promotion occurs before `abs`,
  including for `INT_MIN`. Guards subtract from remaining capacity rather than
  accumulating an unchecked sum. They protect native default-integer sums and
  count increments and match the existing single-point C adapter limits.
  Within these bounds, negative populations, negative `n`, or `n>sum(m)` return
  NaN. Negative observed counts, counts exceeding their populations, or counts
  with the wrong sum give zero mass / negative-infinite log mass.
- Random-table kernels already use bounded sums. Their existing rules remain
  numerical results with status zero: invalid margins or negative table entries
  give NaN; valid margins with an incompatible table give zero mass / negative
  infinity. Margins must be nonnegative with equal totals at most `INT_MAX-1`.
  A zero-total model assigns mass one to its all-zero table; this differs from
  its undefined native mean. No extra batch arithmetic rejection changes these
  existing rules.
- von Mises-Fisher evaluation/mean directions must be finite unit vectors,
  retaining the native `1.1e-5` norm tolerance. Concentration is finite and
  strictly positive; zero concentration remains invalid and gives NaN.
  Existing scaled-Bessel evaluation and tail underflow are unchanged.

All shape and integer preflight checks cover the whole batch before any output
is assigned. A later unsafe count therefore leaves every caller output unchanged.
Numerical NaNs/infinities instead remain successful per-slice results, and later
slices are evaluated. Empty batches check shapes, event capacities and Python
input types/ranges but contain no parameter columns for numerical preflight.

## Output buffers and layout

The output rules match the other [density methods](density_batch_c_api.md):
optional `out={'value': array}` needs an exact-shape, aligned, writable native
float64 array in contiguous C or Fortran layout. It must not overlap original
input storage, including integer views whose overlap would be hidden by casting
to C int. Inputs may be strided, read-only, nonnative byte order or shared with
other inputs; they are copied into separate packed buffers. Call-level errors
raise exceptions and preserve supplied outputs.

The [native bridge](../src/c_api/categorical_density_batch_bridge.f90) uses
event axes first and a shared final `nbatch` axis: vector parameters/counts
are `(event_size,nbatch)`, tables `(n_rows,n_cols,nbatch)`, and scalar
parameters/results `(nbatch)`. It does no broadcasting. Each assumed-shape dummy
has a trailing shape/purpose comment; dimension definitions, minimum sizes,
empty rules, Dirichlet length relationships and arithmetic bounds appear in
the procedure documentation. The reviewed declarations generate a
[shape table](categorical_density_batch_bridge_shapes.md).

The [generated explicit-shape wrappers](../src/c_api/generated/categorical_density_batch_generated.f90)
are declared in
[scifort_generated_categorical_density_batch.h](../include/scifort_generated_categorical_density_batch.h).
For example:

```c
void scifort_dirichlet_logpdf_batch_f64(int m, int k, int nbatch,
    const double *x, const double *alpha, double *value, int *status);

void scifort_random_table_pmf_batch_f64(int n_rows, int n_cols, int nbatch,
    const int *x, const int *row, const int *col, double *value, int *status);
```

Dimension arguments precede arrays, whose order follows the native procedure.
Buffers are caller-owned, contiguous, column-major and disjoint. All pointers
must be valid, aligned, correctly sized and nonnull, including for empty arrays.
Table element `x[i+n_rows*j+n_rows*n_cols*b]` corresponds to native
`x(i+1,j+1,b+1)`; Python accepts batch axes before `i,j`. No Fortran descriptor
crosses C. Existing symbols remain unchanged.

Status 0 means processed, 1 means invalid shapes/products/Dirichlet lengths, and
2 means a count violates the batch arithmetic bounds. Raw `api.density_batch`
methods expose the packed shapes and existing output-dictionary convention.
