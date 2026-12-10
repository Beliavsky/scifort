# Tanh-sinh, QMC and multidimensional cubature interfaces

The [manifest](../bindings/cabi_config/multidimensional_integration.json) generates
[Fortran adapters](../src/c_api/generated/multidimensional_integration_generated.f90),
[C declarations](../include/scifort_generated_multidimensional_integration.h), and
low-level Python methods. A [SciFort bridge](../src/c_api/multidimensional_integration_bridge.f90)
forwards native algorithms and owns option/status conventions and integer
preflight checks. The generator contains no integration formulas or SciFort RNG
policy. Reviewed transport dimensions appear in the
[shape report](multidimensional_integration_shapes.md).

| Native operation | C symbol | Python facade |
| --- | --- | --- |
| `tanhsinh` | `scifort_tanhsinh_f64` | `api.integrate.tanhsinh` |
| `qmc_quad` | `scifort_qmc_quad_f64` | `api.integrate.qmc_quad` |
| Scalar `cubature` | `scifort_cubature_f64` | `api.integrate.cubature` |
| Vector `cubature` | `scifort_cubature_vec_f64` | `api.integrate.cubature_vec` |

`api.multidimensional_integration` is the generated low-level group. Its QMC
method follows the generator's convention of placing the state argument first.
The facade supplies that argument by name and offers the native mathematical
ordering `func, a, b, state`.

```python
import numpy as np
# api is an existing scifort.Scifort instance.
state = api.rng(17)
one_dimensional = api.integrate.tanhsinh(lambda x: np.exp(-x*x), -np.inf, np.inf)
qmc = api.integrate.qmc_quad(np.prod, [0., 0.], [1., 1.], state,
                             n_estimates=4, n_points=256)
scalar = api.integrate.cubature(np.prod, [0., 0.], [1., 1.], rule='genz-malik')
vector = api.integrate.cubature_vec(lambda x: [np.prod(x), np.sum(x)],
    [0., 0.], [1., 1.], n_components=2, rule='genz-malik')
```

Methods return `ArrayResult(status, outputs)`. Scalar fields are `value`,
`abserr` or `standard_error`, and `neval`; cubature also returns `subdivisions`.
Vector cubature returns arrays `values` and `errors` plus the same count fields.
Inspect status before using an estimate. Error summaries retain their native
meaning and are not guarantees for arbitrary integrands.

## Shapes, layout and callback contracts

Native/public/private array comments now describe constrained shapes and
relationships throughout the affected cubature helpers, including active-region
capacity inequalities. C transports only scalars and caller-owned buffers; no
Fortran derived types, allocatables or descriptors cross the boundary.

- Bounds `a` and `b` have shape `(d)`, with `d>=1` for native success. QMC bounds
  must be finite; cubature permits infinite and reversed bounds. Native invalid
  input handling is retained. A zero-volume valid domain returns zero without
  evaluating the integrand.
- Cubature avoidance points have native/C shape `(d,p)`, with one point per
  column, `p>=0`. Their contiguous column-major offset is `i+d*j` for zero-based
  coordinate `i` and point `j`. Python facade points have shape `(p,d)`, one point
  per row, and are transposed/staged by the facade/runtime. Non-native-endian and
  strided inputs are supported. Use `None` to omit the optional argument or an
  explicit `(0,d)` array to supply an empty set. A flat empty list is not a point
  matrix. The low-level generated method requires native `(d,p)` orientation.
- Vector cubature output arrays each have shape `(m)`, with `m>=1` for native
  success. Python requires `n_components` and does not probe the callback to infer
  its length. Scalar callbacks return one real value; vector callbacks return a
  real vector of exactly `m` entries. Cubature uses shared evaluations for all
  components, unlike the earlier componentwise `quad_vec` implementation.
- All C arrays/scalar-output pointers must be valid, non-null and nonoverlapping,
  including empty arrays. Context may be null, must remain live during the call,
  and is never retained. Callbacks are synchronous. C borrowed input vectors are
  read-only and must not be retained. Python callbacks receive owned read-only
  copies, which they may retain safely.

The new project-independent callback forms are:

```c
double point_function(int dimension, const double *point, void *context);
int vector_function(int dimension, const double *point,
                    int components, double *values, void *context);
```

Both are non-pure, so caller context may be updated. The existing pure vector
reduction signature retains its contract. Generated native adapters have explicit
recursion attributes and check lengths before narrowing them to C int. Generic
transport permits independent/empty input and output vectors; the integration
algorithms require positive dimensions/component counts before callback entry.
The vector C callback fills all requested entries and returns zero. A nonzero
return maps to status 8, suppresses later foreign callbacks while native execution
finishes, and preserves all caller outputs, including scalar counts/errors.

Python exceptions, including `BaseException`, are deferred until native return
and re-raised as the original object. Invalid scalar/vector result shape or type
raises `TypeError`. Supplied result arrays are preserved on callback failure.
Side effects in user context or other objects modified inside a callback cannot
be rolled back. Never unwind C/C++ exceptions through Fortran.

## Native options and deliberate limits

Tanh-sinh defaults are `maxlevel=10`, `minlevel=2`, `atol=0` and
`rtol=epsilon(binary64)**0.75`. Finite, semi-infinite, whole-line and reversed
intervals use native transformations. The native error estimate combines the
last refinement difference and truncation-tail estimate. The ABI conservatively
checks the maximum evaluation count across requested levels before entering the
native loop: level `k` visits at most `12*2**k+1` nodes on transformed `[-6,6]`.
The sum must fit the native default integer; on the tested int32 build this means
`maxlevel<=26`. This preflight applies even if convergence could occur earlier.
Invalid levels/tolerances use native status 2; exhaustion of valid refinement
levels returns native status 4, not success.

QMC defaults are eight estimates and 1024 points per estimate. Native SciFort
uses independently scrambled Halton replicates, and advances an explicit
MRG32k3a state. It does not reproduce SciPy's default engine or NumPy RNG streams.
The bridge checks that `n_estimates*n_points` and
`n_estimates*(n_estimates-1)` fit the native integer before allocation/evaluation;
these checks apply before zero-volume short-circuiting too. The point count
must also leave room for the native loop-control increment (`n_points<huge(integer)`). One estimate has NaN
standard error. Native numerical failure, for example a nonfinite callback
result, can advance the stream and leaves the native evaluation-count behavior
unchanged. A Python callback exception restores the caller stream, as other
callback-enabled generated state codecs do. Invalid serialized state returns 5.

The C state buffer has the existing six int64 MRG32k3a components in native order;
its layout is configured in SciFort, not hardcoded in reusable callback logic.
Python uses `api.rng(seed)` owners. Nested QMC calls need distinct state owners;
reusing a stream during an active call raises `RuntimeError`, preserving the
outer stream on exception. Independent states/contexts can be used concurrently. Checked concurrent testing
exposed GNU Fortran recursion-guard failures in non-recursive Halton helpers.
The reviewed Halton initialization/generation path and the explicit-state RNG/
codec helpers now declare recursion; no random recurrence or sequence changes.
Contained codec procedures inherit their module's `implicit none`. Tests retain
runtime recursion checks and stress repeated independent calls.

Cubature defaults are `rule='gk21'`, `rtol=1e-8`, `atol=0`, and
`max_subdivisions=10000`. Rule selectors are 0 `gk21`, 1 `gk15`, 2
`gauss-kronrod` (native gk21 alias), and 3 `genz-malik`. The latter requires at
least two coordinates. Breakpoints are avoidance/splitting points, not weighted
samples. Error estimates, infinite-limit transformations, native invalid-input
handling and refinement limits are preserved. Native formulas, rule coefficients,
license notices and numerical bodies are unchanged; only reviewed recursion
attributes and shape documentation are added to those source modules.

Structured annotations verify basic transport dimensions. Conditional success
requirements and private region-capacity rules remain readable reviewed comments;
they are not claimed as automatically verified conditional assertions.

## Status and validation scope

Statuses 0..4 are native: success, invalid shape, invalid argument, numerical
failure, and maximum refinement/subdivision limit. State decoding uses 5; vector
callback failure uses 8; invalid generated transport extents/null callbacks use 9.
Generated transport/codec rejection preserves outputs. Vector callback failure
preserves all non-status buffers. Other native failures retain native outputs and
may leave a partial estimate; do not interpret status 4 as a successful result.

The [integration tests](../bindings/python/tests/test_multidimensional_integration_c_api.py)
compare values with installed SciPy and analytic integrals, and compare every
new symbol exactly with native calls in a
[Fortran program](../test/test_multidimensional_integration_c_api.f90), including
QMC stream components and all four cubature rule selectors. The
[C client](../bindings/cabi_config/tests/fixtures/multidimensional_integration_client.c)
also compiles as C++11 and checks contexts, callbacks, canaries, state decoding
and count-capacity guards. Three avoidance points in two dimensions exercise
non-square layout. Original advanced-integration and cubature test programs are
compiled with only their aggregate imports narrowed in build copies; their
numerical assertions are unchanged. Existing adaptive/sampled quadrature tests
cover the affected facade/runtime regressions. Original RNG and QMC programs
are also compiled with narrowed aggregate imports, keeping all their assertions;
they validate reference streams, distribution draws and engine behavior after
the declaration-only reentry change.

Focused CMD commands:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_multidimensional_integration_c_api test_adaptive_quadrature_c_api test_quadrature_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_multidimensional_integration_c_api test_adaptive_quadrature_c_api test_quadrature_c_api -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p "test*callbacks.py" -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_shape_contracts.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked integration flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized
flags are `-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The retained adaptive dependency uses its previously reviewed per-source flags.
C11/C++11 clients use `-Wall -Wextra -Werror`. Focused checks cover these callbacks,
native integration paths and generated artifacts. They do not establish full
native-suite or other-platform coverage; `fpm test` remains required before
release/merge.


Local validation on Windows used GNU Fortran/GCC/G++ 17.0.0, experimental
20261129, Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. All 15 independent
callback-generator tests and four shape-contract/formatting tests passed. All
26 consuming integration/regression tests passed in each checked and optimized
build, including the original RNG/QMC and advanced-integration/cubature programs,
exact native/C/RNG-state agreement, strict C11/C++11 clients and repeated
independent concurrent QMC calls.

The fixture uses a 167-source dependency closure of the 886-source production
plan. Original QMC regressions additionally compile their existing sensitivity
provider and reference-table module. Read-only verification checked all 1275
generated artifacts with zero cache misses/parses. Source ASCII, Python syntax,
Fortran line lengths, local documentation links and preserved native numerical
statements were checked. Existing native declaration changes comprise recursion
attributes and inherited codec typing rules. New bridge and Python facade
behavior is tested above. These focused results do not claim full `fpm test`,
a full production shared-library build, or macOS/Linux validation.
