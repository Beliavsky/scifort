# Batched bounded fitting

Batched fitting is a **SciFort extension** over the existing deterministic
[bounded fitting contract](fit_shapes.md). All 130 families have ordinary batch
fits; the 109 continuous families also have censored batch fits. There are 260
C entry points, including the 21 discrete integer-observation partners, and
239 high-level Python methods. Existing vector methods are unchanged.

```python
import numpy as np

# api is an existing scifort.Scifort shared-library instance.
samples = np.array([[0., 1., 2., 3.], [3., 4., 5., 6.]])
result = api.fit.normal_batch(
    samples, lower=[-5., .1], upper=[10., 8.], axis=1,
    guess=[[0., 2.], [4., 2.]])
means = result.params[:, 0]
scales = result.params[:, 1]
converged = result.success

censored = api.fit.normal_censored_batch(
    samples, left=[[.1], [.2]], right=[[4.], [7.]],
    interval=[[[.2, .5]], [[3.2, 3.5]]],
    lower=[-5., .1], upper=[10., 8.], axis=1)
```

## Python shapes and diagnostics

`axis` defaults to zero, accepts negative indices, and selects the sample axis
in arrays of rank 1 through 15. `axis=None` combines all observations into one
fit, flattening in Fortran order. The remaining axes form `batch_shape`.
`params` has shape `batch_shape + (nparams,)`; every diagnostic has shape
`batch_shape`. A vector or `axis=None` returns a parameter vector and scalar
(zero-dimensional array) diagnostics.

Bounds are shared nonempty parameter vectors, in the family order listed in
[fit_shapes.md](fit_shapes.md). Equal bounds fix a parameter. `guess` may be a
shared parameter vector or an array of shape `batch_shape + (nparams,)`.
`max_iter` and `tolerance` are shared controls with the existing vector defaults.

Censored groups have independent sample lengths, common ranks and identical
retained extents. Intervals have a final endpoint dimension of length two;
that endpoint dimension is excluded when interpreting `axis`. Omitted groups
are empty with matching batch dimensions. All groups omitted means one empty
fit. A batch with zero retained elements performs no fits. A slice with no
observations retains the existing invalid-data diagnostic.

`BatchFitResult` contains these arrays:

| Field | Meaning |
| --- | --- |
| `params` | Returned parameters; unavailable estimates are NaN |
| `nllf` | Native negative log likelihood |
| `iterations` | Native optimizer sweep count |
| `evaluations` | Native objective evaluation count |
| `status` | Native fit status: 0 success, 1 iteration limit, 2 invalid input, 3/4 no finite fit |
| `adapter_status` | Existing vector adapter status: 0 processed, 1 shape, 2 invalid data/options, 3 unavailable parameter result |
| `success` | Native success flag and zero adapter status |

Shape, type, extent and call-level option errors raise exceptions. Individual
adapter or optimizer failures remain in the result, and later slices are still
processed. This differs deliberately from the vector Python methods, which
raise for adapter errors and invalid optimizer inputs. Always inspect `success`
and both statuses before using estimates.

Discrete integer arrays select the integer adapter. Integer observations must
fit C `int`; nested Python integers are checked before NumPy promotion. Real
arrays retain the real adapter. Bounds and guesses are binary64 in either case.
Inputs may be strided, nonnative byte order, read-only or aliased: the facade
copies them to disjoint native buffers. It does not accept an `out` argument;
the raw `api.fit_batch` group supports caller-owned output dictionaries.

## Native and C storage

The native assumed-shape procedures are in
[fit_batch_bridge.f90](../src/c_api/fit_batch_bridge.f90). Their reviewed
dimensions, minimum extents and argument shapes also generate the
[shape table](fit_batch_bridge_shapes.md).

The [generated module](../src/c_api/generated/fit_batch_generated.f90) exposes
explicit-shape `bind(c)` procedures, declared in
[scifort_generated_fit_batch.h](../include/scifort_generated_fit_batch.h).
Ordinary samples use `(n,nbatch)` column-major matrices. Censored samples use
five matrices with independent row counts `(nu,nl,nr,ni,ni)` and common
`nbatch`; interval endpoints occupy separate paired matrices. Parameters and
guesses use `(np,nbatch)`, bounds use `(np)`, diagnostics use `(nbatch)`.
Lengths precede arrays; ordinary lengths are `n,np,nbatch`, censored lengths
are `nu,nl,nr,ni,np,nbatch`.

Every pointer must be valid, including empty arrays, and buffers must not
overlap. The caller provides every output buffer. Matrix element counts and
combined per-slice censored counts must fit the default Fortran integer and
C `int`. Fixed-count families require their exact parameter count;
Poisson-binomial permits a variable number of probabilities followed by `loc`.

Global `status=0` means the batch was processed, even if individual fits failed;
1 indicates invalid shapes/counts/products and 2 indicates `has_guess` outside
0/1. No fits run after a global validation error. A zero-column batch still
validates shapes, parameter count and `has_guess`, but does not evaluate bound
values or optimizer controls. Adapter and native fit statuses are separate
per-column outputs. Numerical kernels, endpoint rules and stopping criteria
remain those of the existing bounded fits. This interface makes no claim that
SciPy uses the same optimizer or that batching runs fits concurrently.
