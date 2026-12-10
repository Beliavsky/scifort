# Custom PPF probability plots and PPCC

Three generated C interfaces add caller inverse-CDF callbacks to the existing
native probability plots and probability-plot correlation coefficient (PPCC)
searches/grids. The reusable generator transports a scalar and read-only parameter
vector; SciFort's bridge retains input validation and native numerical behavior.

| Python method | C symbol |
| --- | --- |
| `plot_callbacks.probplot` | `scifort_probplot_callback_f64` |
| `plot_callbacks.ppcc_max` | `scifort_ppcc_max_callback_f64` |
| `plot_callbacks.ppcc_plot` | `scifort_ppcc_plot_callback_f64` |

See the [C header](../include/scifort_generated_probability_plot_callbacks.h),
[manifest](../bindings/cabi_config/probability_plot_callbacks.json),
[bridge](../src/c_api/probability_plot_callbacks_bridge.f90) and
[shape contracts](probability_plot_callbacks_shapes.md). All C adapters, headers
and low-level Python methods are generated. The original
[named plotting interface](probability_plot_c_api.md) and C symbols remain available.

## Python conventions

`api.plots` retains its five named methods and accepts `ppf=` for `probplot`,
`ppcc_max` and `ppcc_plot`. A custom PPF receives
`ppf(float_probability, params)` and returns one real scalar. `params` is an
owned, read-only float64 vector, safe to retain after the call:

- `probplot` forwards the caller's parameter vector without a length/content
  restriction. Omitted parameters give an empty vector.
- PPCC methods supply a one-entry vector containing the current candidate shape.
  No automatic parameter expansion or broadcasting occurs.
- `distribution` is ignored when a custom PPF is supplied, as in the native API.
  Omit `ppf` to retain the existing integer-ID named-distribution contract.

Given an initialized `api = Scifort(...)`:

```python
def power_ppf(probability, params):
    shape = params[0]
    return probability**(1.0 / shape)

data = [0.1, 0.25, 0.5, 0.75, 0.9]
plot = api.plots.probplot(data, [2.0], ppf=power_ppf)
curve = api.plots.ppcc_plot(data, 0.5, 5.0, g=9, ppf=power_ppf)
maximum = api.plots.ppcc_max(data, [0.5, 2.0, 5.0], ppf=power_ppf)
```

The example search uses positive fixed outer bounds because its PPF requires a
positive shape. The middle bracket entry is used only for the native ordering
check. To use a SciPy distribution method, adapt its positional parameters, for
example `ppf=lambda probability, params: scipy.stats.gamma.ppf(probability, *params)`.
That is user callback code; no SciPy dependency is added to the SciFort package.

All methods return the existing `ArrayResult(status, outputs)` layout.
`probplot` returns theoretical `quantiles`, sorted `ordered` observations and
`slope`, `intercept`, `r`. PPCC maximum returns `shape`; PPCC grid returns `grid`,
`correlations`, `n_used`. The separate generated `api.plot_callbacks` group exposes
the same custom operations directly with required `ppf_func` arguments.

Supplied array `out` buffers must have the documented shapes, native dtypes,
alignment, writable Fortran layout, and no overlap with inputs or other outputs.
Scalar results are returned in the result dictionary rather than supplied via
Python `out`. Existing Box-Cox/Yeo-Johnson methods delegate to the named interface.

## Native numerical and error behavior

The bridge rejects every input condition that could reach an existing native
input-termination path. It introduces no library `stop` or `error stop`:

- Probability plots require matching length-n output arrays and fit flag 0/1.
  Custom parameters may have any length, including zero. Empty samples produce
  empty arrays, NaN slope/intercept and correlation zero, even with fitting off.
  Nonempty fitting-off calls return NaN fit summaries. Singleton/nonfinite data
  can yield numerical NaNs. A constant response sample has slope zero and NaN
  correlation when theoretical quantiles are finite/nonconstant.
- Maximum searches use the same intentional safe subset as the named bridge:
  at least two finite, nonconstant observations, and an empty or finite strictly
  increasing two-/three-entry bracket. Empty/two-entry brackets seed expansion;
  three entries fix the outer interval. Callback-dependent shape domains are the
  caller's responsibility. Native iteration/search limits remain unchanged.
- Grids require matching output lengths, finite bounds with upper greater than
  lower, and nonnegative capacity `g`, including zero. Empty samples give zero
  correlations at every requested grid point; singleton/constant/nonfinite
  samples can yield NaNs. PPCC callbacks receive exactly one shape entry.
- Call status is 0 for valid transport, 1 for invalid extents/output shapes or
  a null callback, and 2 for rejected options, bounds, samples or brackets.
  Outputs other than status are undefined on native validation failure.
  C pointers must be valid/non-null and nonoverlapping, including for empty arrays.
- Status 0 does not guarantee a finite result or a converged optimum. A PPF
  returning NaNs can make every correlation invalid; the native search maps these
  to its existing finite sentinel and may return an arbitrary finite shape.
  This behavior is retained. No monotonicity, support or quantile-domain policy
  is imposed by the generic callback transport.

The C callback has signature
`double ppf(double probability, int count, const double *params, void *context)`.
Scalar/count are passed by value. Parameters are borrowed/read-only for `count`
entries; do not retain their pointer. Count can be zero, when the pointer must
not be dereferenced. Context may be null; otherwise keep it live for the call.
Callbacks are synchronous and never retained. A native parameter count exceeding
C `int` returns NaN without invoking foreign code. Context changes follow the
non-pure native interface. Never unwind exceptions through Fortran.

Python exceptions, including `BaseException`, are deferred until native return.
Following invocations in the call skip user code and return NaN. The original
exception is then re-raised, preserving supplied array outputs even after partial
computation. Wrong result shapes/types raise `TypeError`; ordinary attempts to
mutate the read-only parameter copy raise `ValueError`. Context and other user
side effects outside these buffers cannot be rolled back.

Generated adapters, bridge procedures and six active native callback paths
explicitly permit recursion. Nested calls and independent concurrent contexts
are tested. Shared user context still requires caller synchronization. Existing
native numerical bodies/notices are unchanged; the abstract interface gains
`implicit none`, and optional parameter-vector sizing is clarified in comments.

## Validation

The independent `tools/cabi_generator/tests/test_scalar_vector_callbacks.py`
fixture compiles checked/optimized C11/C++11/Python calls with scalar/vector,
scalar and pure-vector signatures in one module. It checks full/empty vectors,
contexts, owned copies, mutation rejection, deferred exceptions, canaries,
reentry and concurrency. All supported callback fixtures are also checked together.

The consuming checks are
`bindings/python/tests/test_probability_plot_callbacks_c_api.py`,
`test/test_probability_plot_callbacks_c_api.f90`, and
`bindings/cabi_config/tests/fixtures/probability_plot_callbacks_client.c`.
They compare every new symbol/result field with direct native calls; compare
power-law plots/grids and correlation objective quality with installed SciPy;
and check invalid inputs, empty calls, overrides, parameter retention, callback
errors, nested searches and independent concurrency.

The six existing named probability-plot test methods are reused without changing
their assertions, including their focused native programs and expected-error child
processes. This avoids rebuilding the original broad special-function test library
solely to run these plot tests. The shared fixture's required hypothesis symbols
remain build dependencies; their unrelated tests are not rerun.

Focused CMD commands:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p "test*callbacks.py" -v
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_probability_plot_callbacks_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_probability_plot_callbacks_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. New C11/C++11
clients use `-Wall -Wextra -Werror`; reused named clients also exercise C++17.
Scope covers all callback signatures, affected plotting/native paths and complete
generated artifacts. Unchanged high-rank generator fixtures and full numerical
`fpm test` are not repeated; a final full suite remains required before release/merge.


Local validation on Windows (GNU Fortran/GCC/G++ 17.0.0, experimental
20261129; Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3): all 11 generator
callback tests passed; all 13 probability-plot cases and all seven existing
scalar-CDF callback regression cases passed in each checked and optimized build.
The consuming build uses a 94-source dependency closure of the 870-source
production plan. Pipeline verification checked all 1263 generated artifacts.
These results do not establish macOS/Linux portability or full native-suite
coverage.
