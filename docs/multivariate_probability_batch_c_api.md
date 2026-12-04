# Batched multivariate probabilities and integration diagnostics

These interfaces are **SciFort extensions** for evaluating existing native
probability routines over parameter batches. They do not change the integration
algorithm or the existing single-point C symbols.

| Python method under `api.probability` | Native calculation | Outputs |
| --- | --- | --- |
| `normal_cdf` | `multivariate_normal_cdf` | `value`, `point_status` |
| `normal_logcdf` | `multivariate_normal_logcdf` | `value`, `point_status` |
| `t_cdf` | `multivariate_t_cdf` | `value`, `point_status` |
| `normal_box` | `qmvn_box` | `value`, `estimated_error`, `n_samples`, `point_status` |
| `t_box` | `qmvt_box` | `value`, `estimated_error`, `n_samples`, `point_status` |

## Python shapes and ownership

Vector inputs have trailing event shape `(n,)`, square matrices `(n,n)`.
Leading axes broadcast across points, locations, matrices, lower limits and
Student t degrees of freedom. The event dimension is positive. A scalar batch
returns zero-dimensional outputs; an empty broadcast batch returns empty
outputs and does not advance the stream. Combined event/batch rank is at most
15; event and complete buffer capacities must fit a C `int`, even for empty
batches. No NumPy broadcasting rules are imposed on native Fortran callers.

CDF methods default to zero location, identity covariance/shape and negative
infinite lower limits. `allow_singular`, `maxpts`, `abseps` and `releps` are
uniform options, not broadcast parameter arrays. Student t CDF retains its native
interface without an absolute-error option. Nonpositive `maxpts` selects the
native default; positive values request an approximate point budget. The native
normal `releps` option is currently informational, as in the single-point API.

```python
import numpy as np

state = api.rng(12345)
result = api.probability.normal_cdf(
    state, [[0., 0.], [1., 1.]], cov=[[1., .3], [.3, 1.]], maxpts=2000)
assert result.status == 0
assert np.all(result.outputs['point_status'] == 0)
assert result.outputs['value'].shape == (2,)

values = np.empty(2)
result = api.probability.t_cdf(
    state, [[0.], [1.]], df=[5., 10.], out={'value': values})
assert result.outputs['value'] is values
```

Inputs may be noncontiguous or nonnative-endian real arrays; they are packed
privately. Optional `out` maps output names to writable, aligned, contiguous
arrays with the exact broadcast shape. Real outputs require native `float64`;
sample counts and point statuses require native `intc`. C and Fortran contiguous
outputs are accepted. Outputs must not overlap original inputs, the stream, or
one another. Shape, storage and option-type errors raise before evaluation.
Raw buffer, state and extent rejection raises `ValueError` with the call status.

## Numerical results and diagnostics

The returned `ArrayResult.status` is zero after all slices have been processed.
Inspect `point_status` for each slice:

- CDF/log-CDF calls return zero for a defined native result and one for NaN.
  These are adapter flags, not detailed native integration diagnostics.
  A valid negative infinite log probability has status zero.
- Box calls return native `qmv` statuses: zero for completed evaluation, one for
  invalid shape, two for invalid parameters and three for a non-PSD matrix.
  The adapter validates common shapes before calling the native box routine.

Box methods operate on centered distributions; subtract location from both
limits when needed. They return the native three-standard-error estimate and
point count, rather than inferring diagnostics from the CDF result. Status zero
does **not** certify convergence to the requested `abseps`; inspect the estimate.
The estimate is not a rigorous error bound. Analytic univariate calls evaluate
zero QMC points and still return the native error estimate. Failures retain
native output conventions, including NaNs and zero sample counts.

```python
result = api.probability.normal_box(
    state, [[1., .25], [.25, 1.]], [-1., -1.], [1., 1.],
    maxpts=2000, abseps=1e-5)
assert result.status == 0
assert result.outputs['point_status'] == 0
assert result.outputs['n_samples'] >= 0
estimated_error = float(result.outputs['estimated_error'])
```

CDF calls preserve native reversed-limit signs, singularity permission,
endpoints, NaNs and log-CDF tail limitations. Box methods preserve the distinct
low-level box convention; they do not add the CDF methods' limit reordering or
location/PSD preprocessing. Positive infinite Student t degrees of freedom use
the native normal limit. No SciPy parity beyond the existing native numerical
contract is implied, and no stable-logarithm algorithm is introduced here.

## Explicit state and execution order

Supply a library-owned `api.rng(seed)` or compatible `StateBuffer` explicitly.
One state advances sequentially with the leftmost broadcast batch index varying
fastest (Fortran order). Values and final state match sequential native calls
in that order. A failed numerical slice does not skip later slices, and retains
whatever state advancement its native calculation performed. Do not use the
same live stream concurrently. Structural rejection preserves state and outputs;
serialized state is validated even for empty batches.

## Native and C layouts

The [assumed-shape bridge](../src/c_api/multivariate_probability_batch_bridge.f90)
documents constrained arrays for all five procedures. The
[reviewed shape table](multivariate_probability_batch_bridge_shapes.md) is
generated from its structured contracts. The bridge's private capacity helper
accepts scalar dimensions only. Existing normal/t and public/private integration
helpers retain their previously reviewed array constraints; public box comments
now explain diagnostic interpretation.

The [generated explicit-shape wrappers](../src/c_api/generated/multivariate_probability_batch_generated.f90)
use `cov(n,n,nbatch)`, vector inputs `(n,nbatch)`, Student t `df(nbatch)` and
output vectors `(nbatch)`. All buffers are contiguous, column-major, aligned,
caller-owned and disjoint, with valid non-NULL pointers even for empty calls.
Only the lower matrix triangle determines the native covariance calculation;
native finite-value validation may inspect both triangles. Do not supply
uninitialized ignored entries. Explicit-shape declarations do not repeat their
extents in trailing comments.

The [C/C++ header](../include/scifort_generated_multivariate_probability_batch.h)
declares five symbols named `scifort_multivariate_<operation>_batch_f64` for
`normal_cdf`, `normal_logcdf`, `t_cdf`, `normal_box` and `t_box`. Dimensions precede
the serialized `int64_t[6]` state. Logical options use C `int` zero/one. Call
status zero means processed, one means invalid dimensions/capacity/logical
flags, and four means invalid serialized state. Native per-point statuses are
returned separately. Existing public symbols and native procedure signatures
are unchanged.

## Focused validation

```bat
set PYTHONPATH=bindings\python
python -m unittest discover -s bindings\python\tests -p test_probability_batch.py -v
fpm test --profile debug --target test_multivariate_probability_batch
```

The Python suite normally builds the configured library in checked and optimized
profiles. For a Windows developer build, `SCIFORT_SPECIAL_BASELINE` can name an
existing compiler-compatible build directory containing `build.json`, modules
and `scifort.dll`. It compiles only the new bridge/wrapper against that unchanged
dependency library. The test covers exact native values, diagnostics and state,
independent univariate references and a bivariate normal orthant identity,
singular/invalid slices, storage layouts, empty/capacity guards and C11/C++17
callers. Cached dependencies retain their original configuration.

### Results on 2026-12-04

All nine focused Python test methods passed in both profiles, including compiled
native Fortran and C11/C++17 clients and executable documentation examples.
The compiler was Equation GNU Fortran/GCC/G++ 17.0.0 20260510 experimental on
Windows, with Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. The new modules used
`-O0 -g -fcheck=all -fbacktrace` for checked builds or `-O3` for optimized builds,
plus `-std=f2018 -fimplicit-none -Werror=implicit-interface` in both. The commands
were:

```bat
set PYTHONPATH=bindings\python
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings\python\tests -p test_probability_batch.py -v
set SCIFORT_SPECIAL_BASELINE=build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings\python\tests -p test_probability_batch.py -v
```

Those baseline directories are local validation caches, not portable paths to
copy on another machine. Fresh native/C agreement tests also compiled all 19
dependency sources from the current build plan with WinLibs GNU Fortran 16.2.0
r3 (`C:\gcc16\mingw64\bin\gfortran.exe`) and Equation GNU Fortran 17
(`C:\equation\bin\gfortran.exe`). Both compilers passed at `-O0 -g` and `-O3`,
with `-fcheck=all -fbacktrace -Werror=implicit-interface -std=f2018 -fimplicit-none`
in all four builds. Each compiler directory led PATH only for its own subprocess.
The source list followed the generated dependency order. The commands had this
form, with every source/object filename expanded explicitly:

```text
<compiler> <flags> -J <build-directory> -I <build-directory> -c <19 dependency sources>
<compiler> <flags> -I <build-directory> test/test_multivariate_probability_batch.f90 <dependency objects> -o <test-executable>
<test-executable>
```

The native/C test also passed on Linux x86-64 Compiler Explorer GNU Fortran 14.2
and 16.2. Those builds concatenated the same dependency closure and test, used
the checked options above, and compiled/executed through the documented
[Compiler Explorer API](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/API.md)
with compiler IDs `gfortran142`/`gfortran162`, `executorRequest: true`,
`execute: true` and `allowStoreCodeDebug: false`. These are Linux checks;
actual macOS confirmation remains for CI.

The unified pipeline generated 968 artifacts. After final comment-only
clarifications, the new manifest's four artifacts were regenerated and its
independent `--check` passed; all 637 build-source hashes were verified against
the final files. This was not a second complete `pipeline --check` run.
Existing generated classes and initialization statements were compared as
Python syntax trees; only the new group/registration was added. Comment-stripped
integration code was unchanged. New Fortran ASCII/line limits, local links,
unattended test layout and diff whitespace were checked.

The full FPM suite was not rerun for these bounded interface additions. The
focused tests cover all five new adapters and their dependency paths; existing
numerical algorithms and generator/runtime implementations are unchanged.
The full-suite requirement before release or merge still applies. Subsequent
comment-only edits were verified to preserve executable statements and did not
trigger numerical reruns.
