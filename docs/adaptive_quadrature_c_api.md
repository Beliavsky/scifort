# Adaptive scalar and vector integration interfaces

[Generated adapters](../src/c_api/generated/adaptive_quadrature_generated.f90)
and the [C header](../include/scifort_generated_adaptive_quadrature.h) expose the
existing native scalar `quad` and vector `quad_vec` implementations. The
[bridge](../src/c_api/adaptive_quadrature_bridge.f90) owns native option/status
policies; the [manifest](../bindings/cabi_config/adaptive_quadrature.json) owns
symbols and transport dimensions. No quadrature algorithm is implemented in the
generator. See the [reviewed shapes](adaptive_quadrature_shapes.md).

| Native operation | C symbol | Python facade |
| --- | --- | --- |
| Scalar adaptive quadrature, including weights | `scifort_quad_f64` | `api.integrate.quad` |
| Componentwise vector adaptive quadrature | `scifort_quad_vec_f64` | `api.integrate.quad_vec` |

`api.adaptive_quadrature` provides the generated low-level methods. The facade
returns `ArrayResult` with integer `status` and `outputs`: `value` or `values`,
`abserr`, and `neval`. Nonzero numerical statuses are retained, rather than
silently treated as successful integration. A small reported error is an estimate,
not a guarantee for arbitrary caller integrands.

```python
import numpy as np
# api is an existing scifort.Scifort instance.
scalar = api.integrate.quad(lambda x: np.exp(-x*x), -np.inf, np.inf)
vector = api.integrate.quad_vec(lambda x: [x*x, np.sin(x)], 0., 1.,
                                n_components=2)
weighted = api.integrate.quad(lambda x: np.exp(-x), 0., np.inf,
                              weight='cos', wvar=2.)
```

## Reproducible external dependency inputs

The development C/Python build pins modern QUADPACK to commit
[`ab42d50794280a8e7996f2ee4cda1f8753dfde5b`](https://github.com/jacobwilliams/quadpack/tree/ab42d50794280a8e7996f2ee4cda1f8753dfde5b).
The [external input configuration](../bindings/cabi_config/external_sources.json)
records its URL, full revision, license hash, all compiled source files, the
included implementation file, reviewed module dependencies, and per-source
compiler options. Implementation files remain in an ignored dependency checkout;
no numerical source is vendored into SciFort. The exact inspected
[license](../LICENSES/quadpack.BSD-3-Clause.txt) is retained, alongside the existing
third-party license record. FPM continues to follow its configured `master`
branch; this change does not claim that FPM is pinned to the ABI-build revision.

Prepare/check dependencies explicitly before generation or a fresh shared-library
build. The preparer uses Git, requires no parser package, validates downloaded
content before publishing the checkout, and refuses to reset an existing checkout
with a different revision or modified recorded files. Generation/checking never
downloads dependencies.

```text
python tools/cabi_generator/external_sources.py bindings/cabi_config/external_sources.json --prepare
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
python bindings/python/build_library.py --prepare-dependencies --checked
```

The generic planner accepts explicit external module records because its normal
source reader deliberately rejects preprocessing and untracked includes. It
verifies every recorded source/include/license hash and rejects ambiguous/cyclic
module dependencies. The generated plan retains extra input hashes and source
options. The shared-library builder verifies these inputs too, compiles sources
requiring special options and their dependencies first, then links the remaining
source closure. Modified includes cannot silently reuse an old build.

The GNU dependency sources use `-frecursive` so nested integrations can reenter
QUADPACK under runtime recursion checks. This option applies only to the external
source files; SciFort's ordinary build flags are unchanged. The dependency also
uses `-std=gnu` for its upstream declaration-order extension; native SciFort
procedures retain `-std=f2018`. Other compilers need
reviewed equivalent configuration and compiled validation; support is not claimed
from the configuration alone.

## Scalar options and native compatibility

Python defaults match the native facade: `epsabs=1.49e-8`, `epsrel=1.49e-8`,
`limit=50`, `limlst=50`, and `maxp1=50`. Scalar callbacks receive one real
integration point and return one real value. Bounds may be finite/infinite and
reversed. Breakpoint vectors are unrestricted transport lengths; native validation
checks their location/count and sorts/deduplicates accepted interior points.
`points=None` omits the optional argument; `points=[]` supplies it. These remain
distinct, including native rejection of supplied breakpoints on infinite intervals.

| Weight name | C selector | `wvar` meaning |
| --- | ---: | --- |
| None | 0 | ignored |
| `cos` | 1 | frequency |
| `sin` | 2 | frequency |
| `alg` | 3 | `(alpha,beta)` endpoint powers |
| `alg-loga` | 4 | `(alpha,beta)`, with left endpoint logarithm |
| `alg-logb` | 5 | `(alpha,beta)`, with right endpoint logarithm |
| `alg-log` | 6 | `(alpha,beta)`, with both endpoint logarithms |
| `cauchy` | 7 | principal-value pole |

The C bridge takes `wvar` and `wvar2` scalars; Python splits the algebraic pair.
An omitted required weight parameter is represented by NaN and follows native
validation. Integrands supplied for weighted integration omit the weight itself.
Native behavior for equal bounds, invalid tolerances, conflicting points/weights,
infinite Fourier cycles, and numerical failures is retained. The ABI additionally
rejects workspace integer formulas exceeding the native integer range before
allocation. For Fourier work the guard conservatively bounds both finite/infinite
workspace formulas, including supplied cycle/moment capacities. Resource exhaustion
within representable capacities remains the caller's responsibility.

## Vector contract and callback failures

Python requires keyword `n_components`; it does not probe the integrand to infer
its length. The callback returns a real vector of exactly that length. The C
callback fills the requested caller-sized scratch vector and returns an integer:

```c
int callback(double x, int count, double *values, void *context);
```

Count may be zero in the reusable transport; native `quad_vec` requires at least
one component. Buffers are borrowed only for the callback, with no retention.
Return zero after filling all entries; a nonzero callback status maps to configured
transport status 8. Remaining invocations skip foreign code and provide NaNs to
the native procedure; caller result/error/evaluation-count buffers are preserved
when that procedure returns. Oversized callback vector lengths follow the same
failure path before narrowing to C `int`.

Python callback exceptions, including `BaseException`, are deferred until native
return, then re-raised as the original exception. Incorrect vector shape/type
raises `TypeError`. Supplied array result buffers are preserved on callback failure.
Side effects in user context or user-owned objects mutated inside a callback
cannot be rolled back. Scalar C callbacks have signature
`double callback(double x, void *context)`; C exceptions must never unwind across
Fortran. Python scalar errors use the existing deferred-error mechanism.

Vector defaults are `epsabs=1e-200`, `epsrel=1e-8`, `limit=10000`, `norm='2'`.
Native `quad_vec` integrates each component through scalar QUADPACK, with separate
evaluation streams and the native absolute-tolerance split. It does not share
SciPy's adaptive vector strategy, evaluation count, interval cache or parallel
worker interface. `norm='max'` selects the maximum component error; C selectors
are 0 for Euclidean and 1 for maximum norm. Error/evaluation summaries follow the
native implementation. Nested and independent concurrent calls are tested;
shared caller context requires synchronization.

## Memory and statuses

All input/output pointers must be valid and non-null, including zero-length
arrays, and nonoverlapping. Arrays are binary64 contiguous column-major buffers;
Python stages accepted strided/endian input vectors and checks supplied outputs.
The context may be null; callbacks are synchronous and never retained.

Statuses 0..7 are native QUADPACK/native-vector statuses: success, subdivision
limit, roundoff, bad integrand, nonconvergence, divergence,
invalid arguments, and Fourier-cycle failure respectively. Status 8 is vector
callback failure; 9 is invalid transport extents or null callbacks. For generated
transport rejection or vector callback failure all non-status outputs are
unchanged. Bridge option/workspace failures return status 6 with NaN values/errors
and zero evaluations. Other native numerical errors retain native output behavior;
inspect status before using an estimate.

## Focused checks

The [Python tests](../bindings/python/tests/test_adaptive_quadrature_c_api.py)
compare all weight modes and vector results with installed SciPy, and exact
native/C results in a [Fortran client](../test/test_adaptive_quadrature_c_api.f90).
The [foreign client](../bindings/cabi_config/tests/fixtures/adaptive_quadrature_client.c)
compiles as strict C11 and C++11 and checks context, null callbacks and complete
output preservation after a partial callback failure. Existing native quadrature
and weighted-QUADPACK test programs are compiled with only their aggregate imports
narrowed in build copies; their assertions are unchanged.

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest discover -s bindings/python/tests -p "test_*quadrature_c_api.py" -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest discover -s bindings/python/tests -p "test_*quadrature_c_api.py" -v
python -m unittest discover -s bindings/python/tests -p test_build_library.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p "test*callbacks.py" -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_external_sources.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_pipeline.py -v
```

Checked integration flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized
flags are `-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
External source options are added per recorded file. C11/C++11 clients use
`-Wall -Wextra -Werror`. Numerical formulas and upstream source files are unchanged.
Full `fpm test` and other-platform validation remain separate pre-release/merge
requirements; focused results cannot establish whole-project coverage.


Local validation on Windows used GNU Fortran/GCC/G++ 17.0.0, experimental
20261129, Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. All 13 callback-generator
tests, eight planner tests, four external-source tests and two builder tests
passed. All 15 consuming integration/regression tests passed in each checked and
optimized build. They include eight adaptive tests and seven retained sampled/
fixed quadrature tests, strict C11/C++11 clients, exact native/C comparisons,
and both original native quadrature/weighted test programs.

The focused closure contains 20 of the 881 production-plan sources. Read-only
verification checked all 1271 generated artifacts with zero misses/parses. Changed
source ASCII, Python syntax, Fortran line lengths, documentation links and
preservation of native numerical statements (apart from recursion attributes)
were checked. No full native `fpm test`, full production shared-library build or
macOS/Linux validation is claimed by these focused results.
