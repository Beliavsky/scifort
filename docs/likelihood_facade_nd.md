# High-level axis-aware likelihoods

`api.likelihood` provides `FAMILY_loglikelihood_nd` and `FAMILY_nnlf_nd` for
all 109 continuous and 21 discrete families. These 260 methods are a
**SciFort extension** for reducing one observation axis or all observations.
The existing vector methods retain their signatures and float return values.

```python
import numpy as np

# api is an existing scifort.Scifort shared-library instance.
sample = np.array([[0.2, 0.4, 0.7], [0.3, 0.5, 0.6]])
result = api.likelihood.normal_nnlf_nd(sample, axis=0, keepdims=True)
values = result.outputs['values']  # shape (1, 3)

counts = np.array([[0, 1, 2], [1, 0, 3]], dtype=np.int64)
result = api.likelihood.binomial_nnlf_nd(counts, n=5, p=0.4, axis=1)
values = result.outputs['values']  # shape (2,)

# Public parameter aliases match the existing vector facade.
inverse_gaussian = api.likelihood.invgauss_nnlf_nd(sample, mu=1.5)
modified_normal = api.likelihood.exponnorm_nnlf_nd(sample, K=2.0)
hypergeometric = api.likelihood.hypergeom_nnlf_nd(counts, M=12, n=5, N=4)

# One shared probability vector, independently sized from observation axes.
poibin = api.likelihood.poisson_binom_nnlf_nd(
    counts, p=[0.2, 0.4, 0.7], axis=1, keepdims=True)
```

Model parameters are keyword-only, with existing names and defaults, including
`loc=0` and continuous `scale=1`. They are shared across slices without
broadcasting. Inverse/reciprocal inverse Gaussian use `mu`, exponentially
modified normal uses `K`, and hypergeometric models use `M` and `N`. Boltzmann
uses `lambda_` and `N`.

Inputs have rank 1-15. `axis=None` reduces all elements; otherwise one integer
axis uses NumPy zero-based and negative indexing. Axis tuples and boolean axes
are rejected. `keepdims` must be boolean. Results are
`ArrayResult(status, outputs)`, including shaped `values`, `rank_out` and an
`out_shape` vector with meaningful extents followed by zero padding. An
all-elements result without keepdims is a zero-dimensional array. Fortran
column-major packing, native slice summation and mathematical behavior are
unchanged; SciPy/NumPy summation may differ in the last bits.

Python type, shape, integer-range and buffer errors raise exceptions. A
nonzero native call status raises `ValueError`. Mathematical NaNs/infinities
remain values in a successful result. Empty reduced slices preserve +0 for
log-likelihood and -0 for NNLF, even with invalid model parameters; empty
retained dimensions produce empty results.

For discrete models, integer observations select the integer reduction only
when every model parameter typed as integer by that reduction is also a
Python/NumPy integer, excluding booleans. Otherwise the real reduction is used;
there is no rounding of noninteger parameters. Negative-binomial `n` remains
real even with integer observations, while binomial `n=5.0` selects the real
path and `n=5` permits the integer path. Integer observations must fit C int
even on the real fallback. Nested Python integer lists and wide signed/unsigned
arrays are checked before conversion can lose values. Explicit real observations
use binary64 behavior. Booleans, complex, string and object observation arrays
are rejected. Continuous observations have no discrete C-int value restriction.

`out` must be a native float64 ndarray of the exact result shape, aligned,
writable and Fortran-contiguous. The returned `values` is that same object.
It cannot overlap original observations or shared probability vectors; checks
precede packing copies. Read-only inputs may overlap each other because shared
vectors are then copied into separate C buffers. Counts and extents must fit
C int and are checked before allocation/packing.

The explicitly typed `api.likelihood_nd` methods remain available with native
parameter names and separate real/integer method names. See the
[continuous contracts](continuous_likelihood_nd_c_api.md),
[discrete contracts](discrete_likelihood_nd_c_api.md) and
[generator policy](../tools/cabi_generator/README.md#named-reduction-facades).
No native Fortran signature, C entry point or assumed-shape constraint changes.
