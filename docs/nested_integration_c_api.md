# Nested integration and Lebedev sphere rules

Five generated entry points expose the existing native nested quadrature and
Lebedev modules. The generator emits C declarations, explicit-shape Fortran
adapters and low-level Python methods from
[nested_integration.json](../bindings/cabi_config/nested_integration.json).
[The bridge](../src/c_api/nested_integration_bridge.f90) only forwards numerical
work and checks workspace or output dimensions. It contains no quadrature
algorithm, coefficients or duplicate Lebedev order table.

| C symbol | Python facade | Native operation |
| --- | --- | --- |
| `scifort_dblquad_f64` | `api.integrate.dblquad` | Two nested scalar integrals |
| `scifort_tplquad_f64` | `api.integrate.tplquad` | Three nested scalar integrals |
| `scifort_nquad_f64` | `api.integrate.nquad` | Arbitrary dimension, callable axis bounds |
| `scifort_lebedev_size` | `api.nested_integration.lebedev_size` | Query node count |
| `scifort_lebedev_rule_f64` | `api.integrate.lebedev_rule` | Unit-sphere points and surface weights |

## Coordinates, bounds and errors

All Python methods return `ArrayResult(status, outputs)`. Nested integration
outputs are `value` and `abserr`. `dblquad` calls `func(y,x)`, with bounds
`gfun(x)` and `hfun(x)` for y. `tplquad` calls `func(z,y,x)`; y bounds take x,
and z bounds take `(x,y)`. Python accepts real constants in place of these
bound callbacks. Each C callback has a separate borrowed context pointer.

Python `nquad(func, ranges)` calls `func(*coordinates)`, innermost coordinate
first. Each range is a real pair or a callable receiving only its outer
coordinates, also innermost first. For example:

```python
from scifort import Scifort

api = Scifort()
result = api.integrate.nquad(lambda y, x: x + 2*y,
                            [lambda x: (x, 2*x), (0, 1)])
assert result.status == 0
assert abs(result.outputs['value'] - 4/3) < 1e-12
```

The low-level `api.nested_integration.nquad` accepts `func(point)` and
`ranges(axis, point) -> (lower, upper)`. Its axis is **one-based**, matching
Fortran: axis 1 is innermost. Point length equals `ndim`; only
`point[axis:]` contains defined outer coordinates when requesting bounds.
Other entries must not be read. The C bounds callback receives axis, point
length, borrowed read-only point, two writable scalar pointers and context,
returning integer zero on success. Python point callbacks receive owned,
read-only copies, safe to retain.

Native reversal and infinite limits are preserved. `epsabs`, `epsrel` and
`limit` are shared across levels; defaults are 1.49e-8, 1.49e-8 and 50.
`abserr` is the maximum native error estimate over all levels, not a proven
total multidimensional error bound. Native QUADPACK statuses remain 0..7;
6 includes invalid dimension/tolerances/workspace. Workspace arithmetic is
checked before native allocation. The ABI adds 8 for a nonzero paired-output
callback status and 9 for invalid transport such as a null callback. A paired
callback failure preserves ordinary caller outputs and skips subsequent foreign
callbacks while native execution finishes. Native numerical errors otherwise
retain native output semantics. Python callback exceptions are deferred until
return and re-raised as the original exception object.

Contexts must stay live and are never retained. User side effects cannot be
rolled back. No exception may unwind through Fortran. The reviewed native and
adapter paths permit callback reentry and independent concurrent contexts.
SciPy's `args`, per-axis `opts`, `full_output` and parallel workers are not
provided; closures can capture parameters. Native recursion depth, allocation
failure handling and adaptive convergence limitations remain applicable.

## Lebedev storage

The native routine supports 32 algebraic orders from 3 through 131. The size
query calls it and returns `count`, zero on failure. The fill operation takes
exact-size column-major points `(3,count)` and weights `(count)`, returning
`n_used=count` on success. Weights sum to `4*pi`; some supported rules have
negative weights. Do not assume nonnegative weights.

The Python facade queries the native count before allocation and returns named
`points`, `weights` and `n_used`. Optional output arrays follow the generated
runtime's usual dtype, shape, layout and aliasing checks. Invalid orders return
status 2 with empty arrays and zero `n_used`; no supplied output is written in
that query-failure case. Native allocation failure is status 3. Fill shape
errors are status 1; output arrays are undefined on native fill failure and
must not be inspected. Transport extent errors return 9 before changing caller
storage. All explicit-shape C array pointers must be valid, including empty
buffers; scalar output/status pointers must be valid and non-null.

[Readable and structured bridge shapes](nested_integration_shapes.md) supplement
the [generated C declarations](../include/scifort_generated_nested_integration.h).
Native constrained arrays, including private Lebedev expansion helpers, have
readable trailing FORD shape comments. Native numerical bodies and third-party
notices are retained.

## Focused verification

The independent generator fixture covers both new callback protocols without
SciFort imports. Consuming tests cover exact native/C results for every new
symbol and all 32 Lebedev orders, analytic/SciPy comparisons, variable and
infinite bounds, invalid options, original exception identity, reentry,
concurrent contexts, strict C11/C++11 clients and partial callback failure with
caller-output canaries. Original nested/Lebedev programs retain their assertions
in build copies with only aggregate imports narrowed.

CMD commands, after the existing
[explicit QUADPACK preparation](adaptive_quadrature_c_api.md#reproducible-external-dependency-inputs):

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_nested_integration_c_api -v
python -m unittest test_adaptive_quadrature_c_api test_quadrature_c_api test_multidimensional_integration_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_nested_integration_c_api test_adaptive_quadrature_c_api test_quadrature_c_api test_multidimensional_integration_c_api -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p "*callback*.py" -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The pinned QUADPACK dependency retains its reviewed per-source flags.
These focused checks do not establish full-suite or other-platform coverage;
`fpm test` remains required before release/merge.

Local validation used Windows, GNU Fortran/GCC/G++ 17.0.0 experimental
20261129, Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. The eight new tests and
26 related integration regressions passed with runtime checks; all 34 passed
with optimization. The focused new fixture compiles a 21-source closure from
the 890-source production plan, including the pinned QUADPACK dependency.
All 17 callback-generator tests and 28 related Python array, output, shape and
pipeline tests passed. The latter used:

```text
set PYTHONPATH=tools/cabi_generator/tests
build\cabi-generator-venv\Scripts\python.exe -m unittest test_python_arrays test_python_generator test_output_only_arrays test_optional_arrays test_scalar_outputs test_shape_contracts test_pipeline -v
```

ASCII source, Python syntax, JSON, Fortran line lengths and local documentation
links were checked. Read-only generation verification checked all 1279 artifacts
with zero cache misses or parses. Native numerical/declarative tokens were
compared after removing comments and the reviewed recursion/inherited typing
changes; numerical statements and tables are preserved.
These results do not claim a full production shared-library
build, a full numerical suite run, or macOS/Linux validation.
