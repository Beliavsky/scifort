# Poisson-binomial and normal-inverse-gamma parameter batches

These **SciFort extensions** add twelve native/C/Python batch operations around
existing numerical routines. Existing single-point interfaces and numerical
algorithms are unchanged. The generated raw group is `api.distribution_batch`;
the convenient family facades are `api.poisson_binom_batch` and
`api.normal_inverse_gamma_batch`.

| Family facade | Methods | Output arrays |
| --- | --- | --- |
| `poisson_binom_batch` | `pmf`, `logpmf`, `cdf`, `sf`, `logcdf`, `logsf`, `ppf`, `isf` | `value`, `point_status` |
| `poisson_binom_batch` | `logpmf_derivative_p` | `logf`, `dpvec`, `point_status` |
| `normal_inverse_gamma_batch` | `pdf`, `logpdf` | `value`, `point_status` |
| `normal_inverse_gamma_batch` | `rvs` | `x`, `s2`, `point_status` |

## Poisson-binomial shapes and numerical conventions

`p` has a trailing Bernoulli-trial axis `(n,)`; leading axes broadcast with
observations/probabilities and `loc`. Outputs have the broadcast shape, with an
additional trailing trial axis for `dpvec`. Require `1 <= n < INT_MAX`: native
probability tables need `n+1` entries. Event and complete buffer capacities must
fit C `int` even for empty batches. Counts and probabilities are transported as
binary64 real values, matching the existing real-observation native interface.

```python
import numpy as np

p = np.array([[[.2, .5, .8]], [[.1, .4, .9]]])
result = api.poisson_binom_batch.pmf(np.arange(4.), p)
assert result.outputs['value'].shape == (2, 4)
assert np.all(result.outputs['point_status'] == 0)
np.testing.assert_allclose(result.outputs['value'].sum(axis=1), 1.)

score = api.poisson_binom_batch.logpmf_derivative_p([0., 1., 2., 3.], [.2, .5, .8])
assert score.outputs['logf'].shape == (4,)
assert score.outputs['dpvec'].shape == (4, 3)
```

Native support conventions are retained: PMF rejects fractional shifted counts
with zero mass; tail methods floor after subtracting the support shift. At
probability zero PPF returns `loc-1`, and at probability one it returns `loc+n`.
ISF uses the opposite endpoint ordering. These nominal-support endpoint rules
also apply when some trials are deterministic. Native inverse decisions at CDF
jumps and all existing numerical limitations remain unchanged.

`logpmf_derivative_p(count,p)` is the existing SciFort extension for the analytic
probability-vector score. It takes an unshifted integer-valued observation and
has no `loc` argument. At deterministic trial probabilities it uses the native
inward derivative. An impossible observation can have log mass negative infinity
and NaN derivatives. Direct native log-tail/log-mass results are retained even
when ordinary probabilities underflow.

The adapter evaluates the native routine once per parameter slice. It does not
cache probability tables across repeated parameter vectors or introduce a new
quantile algorithm.

## Normal-inverse-gamma densities and paired sampling

`pdf(x,s2,mu=0,lmbda=1,a=1,b=1)` and `logpdf` broadcast both components and all
parameters. `s2` is the variance component; the positive shape/scale/precision
requirements and native support behavior are unchanged. Native branch ordering
also remains unchanged: for valid parameters, a nonpositive variance component
produces zero density/negative infinite log density before inspecting `x` for
NaN. The existing formulas' overflow/underflow limitations are preserved.

```python
result = api.normal_inverse_gamma_batch.logpdf(
    [[-1.], [0.], [1.]], [[.5, 1., 2.]], a=3., b=2.)
assert result.outputs['value'].shape == (3, 3)

state = api.rng(12345)
samples = api.normal_inverse_gamma_batch.rvs(
    state, mu=[[0.], [1.]], lmbda=2., a=[3., 4., 5.], b=2.)
assert samples.outputs['x'].shape == (2, 3)
assert samples.outputs['s2'].shape == (2, 3)
assert np.all(samples.outputs['point_status'] == 0)
```

Sampling infers output shape from broadcast parameters. Optional `size` specifies
the complete output shape and must be an integer or tuple of nonnegative integer
extents, compatible with those parameters. Scalar defaults with absent `size`
produce one zero-dimensional pair; `size=()` also requests one pair. Empty
output shapes make no numerical calls but still validate the explicit serialized
stream. Size extents and total size must fit C `int`; total rank is at most 15.

Draws advance one library-owned stream in Fortran batch order (the leftmost
batch index varies fastest). Each valid native pair consumes two uniforms;
invalid native parameters produce NaNs and consume none. Other numerical results
and state advancement follow the native call exactly. Later slices continue
after failures. Do not share a live stream between concurrent calls.

```python
x = np.empty((2, 3))
s2 = np.empty((2, 3), order='F')
result = api.normal_inverse_gamma_batch.rvs(
    state, a=4., b=3., size=(2, 3), out={'x': x, 's2': s2})
assert result.outputs['x'] is x
assert result.outputs['s2'] is s2
```

## Status and storage contracts

All calls return `ArrayResult(0,outputs)` after processing the batch. Per-point
flags are **NaN indicators**, not full validity/convergence certificates:

- zero: none of that point's returned numerical values is NaN;
- one: at least one returned numerical value is NaN, including a score component
  or either member of a sampled pair.

Infinity, support zero and negative infinite logarithms remain defined native
outputs and do not alone produce a point error. Gradient NaNs do produce a point
error even when the accompanying log mass is negative infinity. Invalid parameter
slices retain native values and later slices continue.

Optional `out` maps output names to exact-shaped writable, aligned, native-endian
NumPy arrays: `float64` for numerical outputs and `intc` for `point_status`.
C- and Fortran-contiguous outputs are accepted. Inputs may be strided,
nonnative-endian real arrays. Outputs must not overlap original inputs, one
another, or the mutable stream. Parameter inputs must also be disjoint from the
stream. Shape/type/storage rejection precedes evaluation and preserves caller
buffers/state. The refactored private batch packer is shared with multivariate
fitting/marginal facades; their public signatures and behavior are retained.

## Native and C interfaces and documentation

The [native bridge](../src/c_api/distribution_batch_bridge.f90) documents all twelve
public assumed-shape procedures and its private capacity helper. Its
[generated shape table](distribution_batch_bridge_shapes.md) checks declared
tuples against the reviewed manifest. The original Poisson-binomial public and
private array declarations, probability-table layouts, gradient output and
normal-inverse-gamma paired-array routine were reviewed and already document
their required shapes. Unrestricted candidate-validation arrays retain their
documented unrestricted-length convention. No native numerical source changed.

The [generated wrappers](../src/c_api/generated/distribution_batch_generated.f90)
and [C/C++ header](../include/scifort_generated_distribution_batch.h) use symbols
`scifort_<native-procedure>_batch_f64`. Poisson-binomial calls lead with dimensions
`n,nbatch`, taking `p(n,nbatch)` and outputting `dpvec(n,nbatch)` for scores;
other arrays have length `nbatch`. Normal-inverse-gamma calls lead with `nbatch`,
and all component/parameter/output arrays have that length. The sampling call
also takes caller-owned `int64_t[6]` state.

All raw arrays use column-major contiguous, aligned, disjoint, caller-owned
storage. All pointers must be valid, nonnull and adequately sized, including
empty arrays. Call status one rejects shapes/workspace capacities before native
evaluation. Invalid serialized sampling state returns four without advancing it,
including empty calls. Native Fortran state objects must already be initialized.
Python raises `ValueError` on nonzero call status. Explicit-shape declarations
show extents directly and do not repeat them in trailing comments.

## Focused checks

```bat
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test_distribution_batch.py -v
python -m unittest discover -s bindings\python\tests -p test_multivariate_parameters_batch.py -v
fpm test --profile debug --target test_distribution_batch
```

Windows developers may set `SCIFORT_SPECIAL_BASELINE` to an existing compatible
build directory with `build.json`, modules and `scifort.dll` to compile only new
adapters; otherwise the Python suite builds the configured library in both
profiles. Tests cover exact native/C agreement for all twelve operations,
independent rational Bernoulli enumeration/scores, density product references,
paired quantile references, exact RNG order, support/tail/invalid behavior,
empty/capacity/storage guards and C11/C++17 clients. Multivariate parameter tests
cover the shared packer's existing optional, integer-index and matrix pathways.

Validation on 2026-12-04 passed all 11 new Python integration tests and all 10
multivariate-parameter regression tests in both checked and optimized builds.
The Windows shared-library compiler was Equation gfortran
17.0.0 20260510 (experimental), with `-O0 -g -fcheck=all -fbacktrace` and `-O3`
profiles. Both used `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The tests compiled the new adapters against compatible cached dependencies.

The complete 15-source dependency closure was also compiled afresh with Windows
gfortran 16.2.0 (WinLibs r3) and the same gfortran 17, each at `-O0 -g` and `-O3`
with `-fcheck=all -fbacktrace -std=f2018 -fimplicit-none
-Werror=implicit-interface`. Each executable ran `test/test_distribution_batch.f90`
successfully. Linux gfortran 14.2 and 16.2 passed that native/C test through
Compiler Explorer with the checked flags. These checks do not establish macOS
results.

The generation pipeline produced 976 artifacts; all 641 registered source hashes
matched the final files. The independent manifest check passed:

```bat
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\generate.py bindings\cabi_config\distribution_batch.json --check
```

Existing generated Python classes and the low-level Python runtime were
unchanged. Local documentation links and new Fortran ASCII/line limits passed.
This focused scope covers the new wrappers, their numerical dependencies and
the shared Python packer. The full `fpm test` suite remains a pre-merge/CI check.
