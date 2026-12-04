# Batched multivariate fitting and marginal parameters

These **SciFort extensions** wrap existing native calculations without changing
their algorithms or existing public interfaces. The Python facade is
`api.multivariate_parameters`; the generated raw group is
`api.multivariate_parameters_batch`.

| Facade method | Native procedure | Result outputs |
| --- | --- | --- |
| `normal_fit` | `multivariate_normal_fit` | `mean`, `cov`, `point_status` |
| `normal_marginal` | `multivariate_normal_marginal` | `marginal_mean`, `marginal_cov`, `point_status` |
| `t_marginal` | `multivariate_t_marginal` | `marginal_loc`, `marginal_shape`, `point_status` |

## Python fitting shapes and fixed parameters

`normal_fit(data, *, fixed_mean=None, fixed_cov=None, out=None)` accepts trailing
data shape `(k,n)`: observations are rows, variables are columns. Leading batch
axes broadcast with fixed means of trailing shape `(n,)` and fixed covariances
of trailing shape `(n,n)`. Both observation and variable counts must be positive;
`k=1` is permitted. Empty leading batches are supported, including when fixed
parameters are present. All fits in a call share observation and variable counts.

The covariance uses the maximum-likelihood divisor `k`, not `k-1`. A supplied
mean is held fixed, and the estimated covariance is centered on that mean.
Supplied fixed covariance matrices must be finite and positive-semidefinite;
their lower triangle determines the symmetric output. Singular fixed
covariances are accepted. When a fixed parameter is absent, its native optional
dummy is absent; zero arrays are not substituted as fitted constraints.

```python
import numpy as np

data = np.array([[0., 1.], [2., 3.], [4., 1.]])
result = api.multivariate_parameters.normal_fit(data)
assert result.status == 0
assert result.outputs['point_status'] == 0
np.testing.assert_allclose(result.outputs['mean'], [2., 5/3])
np.testing.assert_allclose(result.outputs['cov'], [[8/3, 0.], [0., 8/9]], atol=2e-15)

# One data set with three broadcast fixed means gives three separate fits.
result = api.multivariate_parameters.normal_fit(
    data, fixed_mean=[[0., 0.], [1., 1.], [2., 2.]])
assert result.outputs['mean'].shape == (3, 2)
assert result.outputs['cov'].shape == (3, 2, 2)
```

## Python marginal shapes and index semantics

`normal_marginal(dimensions, mean, cov, *, out=None)` and
`t_marginal(dimensions, loc, shape, *, out=None)` accept trailing integer index
shape `(m,)`, vector shape `(n,)` and square matrix shape `(n,n)`. Leading batch
axes broadcast. Require `1 <= m <= n`. Each index list selects variables in the
requested order and must contain distinct indices. Different lists may be
supplied for different batch positions.

Python indices are zero-based and are checked before conversion: every value
must be in `[0,n)` and fit C `int`. Floats, booleans and out-of-range/wide integers
are rejected without changing outputs. Signed/unsigned integer arrays, read-only
arrays, nonnative byte order and strided inputs are accepted when their values
fit the contract. The adapter copies indices and adds one for native/C calls;
caller arrays are unchanged. Duplicate indices remain per-slice native errors.
The raw generated Python group follows this same zero-based policy.

Only the lower matrix triangle determines the selected symmetric matrix, but all
entries must be finite. Extraction retains native validation: it does not add a
PSD test. Student t marginal shape is a submatrix of the original shape; retain
the original degrees of freedom when using the result.

```python
indices = np.array([[2, 0], [1, 2]], dtype=np.int64)
result = api.multivariate_parameters.normal_marginal(
    indices, [10., 20., 30.], np.diag([1., 2., 3.]))
np.testing.assert_array_equal(result.outputs['marginal_mean'], [[30., 10.], [20., 30.]])
np.testing.assert_array_equal(indices, [[2, 0], [1, 2]])

result = api.multivariate_parameters.t_marginal([1, 0], [10., 20.], np.eye(2))
np.testing.assert_array_equal(result.outputs['marginal_loc'], [20., 10.])
```

## Statuses, ownership and failure handling

Calls return `ArrayResult(status, outputs)`. Call status zero means all slices
were processed; inspect each `point_status` before using its parameters. Native
per-slice codes are preserved. For fitting, nonfinite data produces native status
one and NaNs in both outputs; invalid fixed means produce status two and NaNs
in both outputs. Invalid fixed covariance produces status two, retaining the
computed/fixed mean and setting the covariance to NaN. Later fits still run.

Marginal duplicate/nonfinite parameters produce native status two. The new batch
bridge initializes marginal outputs to NaN before evaluation, so failed slices
contain NaNs and later successful slices still return selected parameters.
Existing single-point routines retain their own output-preservation contract.
Invalid C/Fortran indices are also per-slice failures; Python range errors are
rejected before the native call as described above.

Optional `out` maps output names to exact-shaped, native-endian NumPy arrays:
`float64` for parameters, `intc` for point statuses. Arrays must be writable,
aligned and C- or Fortran-contiguous. Inputs may be strided or nonnative-endian;
private packing handles transport. Outputs must not overlap original data,
fixed parameters, indices or other outputs. A scalar batch returns event-shaped
parameter outputs and a zero-dimensional point status; an empty batch returns
the corresponding empty shapes. Combined batch/event rank is at most 15.

Every event and full buffer capacity must fit C `int`, even for empty batches.
These checks precede packing/evaluation. Structural/type/storage errors raise
before evaluating any slice and preserve caller buffers. A rejected raw call
raises `ValueError` with the native call-level status. The native/C batch call
status is one for invalid extents, shapes, capacities or presence flags.

```python
mean = np.empty(2)
cov = np.empty((2, 2), order='F')
result = api.multivariate_parameters.normal_fit(data, out={'mean': mean, 'cov': cov})
assert result.outputs['mean'] is mean
assert result.outputs['cov'] is cov
```

## Native and C contracts

The [assumed-shape bridge](../src/c_api/multivariate_parameters_batch_bridge.f90)
documents all public constrained arrays and its private capacity helper. Its
[generated shape table](multivariate_parameters_batch_bridge_shapes.md) checks
reviewed tuples/dimension definitions against the manifest. Native fitting and
marginal declarations have explicit argument shapes and index ranges; the
normal/t private parameter-processing and symmetric-copy helpers retain their
previously documented relationships and capacities.

The [generated wrappers](../src/c_api/generated/multivariate_parameters_batch_generated.f90)
and [C/C++ header](../include/scifort_generated_multivariate_parameters_batch.h)
expose:

- `scifort_multivariate_normal_fit_batch_f64`: dimensions `n,k,nbatch`, data
  `(n,k,nbatch)`, mean `(n,nbatch)`, covariance `(n,n,nbatch)`, point statuses
  `(nbatch)`, and optional fixed buffers of matching vector/matrix shapes.
- `scifort_multivariate_normal_marginal_batch_f64` and
  `scifort_multivariate_t_marginal_batch_f64`: dimensions `n,m,nbatch`, indices
  `(m,nbatch)`, vectors `(n,nbatch)`, matrices `(n,n,nbatch)`, marginal vectors
  `(m,nbatch)` and matrices `(m,m,nbatch)`, plus statuses `(nbatch)`.

C/Fortran indices remain **one-based**. Event axes lead, the final axis is batch,
and buffers use contiguous column-major storage. All pointers must be valid,
nonnull, sufficiently sized and disjoint, including empty/ignored buffers.
Generated declarations already show explicit extents and do not repeat them in
trailing comments. Fixed-parameter presence flags use C `int` zero/one. A zero
flag ignores that buffer's values; a one flag copies it into an allocated optional
actual so native `present(...)` semantics are retained. Invalid flags reject
before optional copies or native calls. The existing memory preconditions still
apply to full-sized ignored placeholder buffers.

The reusable generator now permits optional rank-three real `intent(in)` arrays
and rank-two required integer index translations. Existing rank/type/flag
restrictions and higher-rank rejection remain in place. No numerical kernels,
existing symbols or generated runtime implementations changed.

## Focused checks

```bat
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test_multivariate_parameters_batch.py -v
fpm test --profile debug --target test_multivariate_parameters_batch
```

The Python integration suite normally builds checked and optimized shared
libraries. Windows developers may instead set `SCIFORT_SPECIAL_BASELINE` to an
existing compatible build directory containing `build.json`, module files and
`scifort.dll`; this compiles just the new bridge/wrapper against unchanged
dependencies. Cached dependencies retain their original build settings.

Independent generator fixtures cover optional cube presence/layout and batched
index conversion, malformed policies, invalid types/ranges, output preservation
and caller-input immutability. Project checks cover all four fit modes, native/C
agreement, independent MLE references, marginal order/lower-triangle behavior,
partial failures, broadcasting, empty/capacity/storage guards and C11/C++17 clients.

### Validation on 2026-12-04

All ten Python integration test methods passed in both checked and optimized
profiles, including the native Fortran test, C11/C++17 clients and documentation
examples. Validation used Windows Equation GNU Fortran/GCC/G++ 17.0.0 20260510
experimental, Python 3.13.3, NumPy 2.2.6 and fparser 0.2.5. The new modules used
`-O0 -g -fcheck=all -fbacktrace` or `-O3`, with
`-std=f2018 -fimplicit-none -Werror=implicit-interface` in both profiles.
The exact integration commands were:

```bat
set PYTHONPATH=bindings\python
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings\python\tests -p test_multivariate_parameters_batch.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings\python\tests -p test_multivariate_parameters_batch.py -v
```

These baseline directories are local caches, not portable paths. Fresh native/C
tests also compiled the complete 18-source dependency closure with WinLibs GNU
Fortran 16.2.0 r3 (`C:\gcc16\mingw64\bin\gfortran.exe`) and Equation GNU Fortran
17 (`C:\equation\bin\gfortran.exe`), at both `-O0 -g` and `-O3`. All four builds
passed with `-fcheck=all -fbacktrace -Werror=implicit-interface -std=f2018
-fimplicit-none`. Compiler directories led PATH only within their own subprocess.
Each dependency source was compiled in generated order, then linked with
`test/test_multivariate_parameters_batch.f90` using the same flags:

```text
<compiler> <flags> -J <directory> -I <directory> -c <18 dependency sources>
<compiler> <flags> -I <directory> test/test_multivariate_parameters_batch.f90 <dependency objects> -o <test-executable>
<test-executable>
```

Linux x86-64 Compiler Explorer GNU Fortran 14.2 and 16.2 passed the same
native/C test with checked flags. Those runs concatenated the dependency sources
and test in order, using the documented
[Compiler Explorer API](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/API.md),
compiler IDs `gfortran142`/`gfortran162`, `executorRequest: true`, `execute: true`
and `allowStoreCodeDebug: false`. Actual macOS execution remains for CI.

Twenty-one focused generator tests passed, covering the two extensions and
existing optional arrays, index rules, numeric rank-three inputs/outputs,
Python array metadata and array-function adapters. The commands were run as
focused subsets:

```bat
set PYTHONPATH=tools\cabi_generator;tools\cabi_generator\tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_optional_arrays test_rank_three_optional_arrays -v
build\cabi-generator-venv\Scripts\python.exe -m unittest test_zero_based_indices -v
build\cabi-generator-venv\Scripts\python.exe -m unittest test_rank_three_inputs test_rank_three_outputs test_python_arrays test_array_functions -v
```

The full interface pipeline generated 972 artifacts, and the new manifest's
independent `--check` passed. All 639 build-source hashes matched the final
files. Existing generated Python classes/initialization were compared as syntax
trees; only the new group and registration were added. Existing native normal/t
executable statements and the generated Python runtime were unchanged. Local
links, new source ASCII/line limits, unattended test layout and diff whitespace
were checked.

The focused scope covers the new adapters, their full dependency closure and
the generator validation branches that changed. The full FPM suite and a second
full pipeline computation were not run; the full-suite requirement before a
release or merge still applies. Subsequent documentation-only edits do not
require repeating numerical tests.
