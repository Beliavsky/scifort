# Scalar solver interfaces

The generated C adapters and `api.optimize` Python facade call the native scalar
solvers. They preserve optional arguments, callback presence, native defaults,
work counts and all fields of the scalar result records. Numerical failure
returns a record that can be inspected.

| Python method | Native operation | Optional array constraints |
| --- | --- | --- |
| `root_scalar` | Automatic selection or an explicit scalar root method | Bracketing methods use the first two entries of a bracket with at least two entries; open methods ignore it |
| `bisect` | Bisection on two scalar endpoints | None |
| `brentq` | Brent root search | None |
| `brenth` | Brent root search with hyperbolic extrapolation | None |
| `ridder` | Ridders root search | None |
| `toms748` | TOMS748 root search, including the native `k` option | None |
| `newton` | Native Newton, Halley or secant selection | None |
| `bracket_root` | Scalar root-bracket expansion | None |
| `minimize_scalar` | Automatic selection or Brent, bounded or golden search | Brent/golden use two or three bracket entries; bounded search uses two bounds and ignores the bracket |
| `bounded` | Bounded scalar minimization | None |
| `brent` | Brent scalar minimization | `bracket` has two or three entries |
| `golden` | Golden section minimization | `bracket` has two or three entries |
| `bracket` | Downhill triple search | None |
| `bracket_minimum` | Scalar minimum-bracket expansion | None |

These are requirements for valid native inputs. The adapters also transport
empty and other incorrectly sized arrays so the native routine can return its
documented invalid-input result. Omitted arrays remain absent. For minimization,
omitting a bracket permits native bracket search; bounds select the bounded
method by default. Bounds cannot be combined with an explicitly selected Brent
or golden method.

The native [`root_scalar`](../src/optimize/root_scalar.f90) and
[`minimize_scalar`](../src/optimize/minimize_scalar.f90) sources document the
corresponding assumed-shape arguments. The private bracket-preparation helper
also documents its valid lengths. Their numerical statements are unchanged.

## Python calls and results

```python
from scifort import Scifort

# Use a shared-library path returned by bindings/python/build_library.py.
api = Scifort(library_path, dll_directories=compiler_runtime_directories)

root = api.optimize.root_scalar(
    lambda x: x*x - 2, bracket=[0.0, 2.0], method="brentq"
)
assert root.success
print(root.root, root.iterations, root.function_calls, root.method)

minimum = api.optimize.minimize_scalar(
    lambda x: (x - 1.25)**2 + 3, method="bounded", bounds=[-2.0, 3.0]
)
print(minimum.x, minimum.fun, minimum.status)

failed = api.optimize.brentq(lambda x: x*x + 1, -1.0, 1.0)
assert not failed.success
print(failed.status, failed.flag, failed.function_calls)
```

Pass separate scalar callables for `fprime` and `fprime2`; `None` preserves their
native absence. Each callback receives one Python float and returns one real
scalar. Capture additional Python parameters in a closure. SciPy's packed
function/derivative tuple convention is not part of this native interface.
Method selectors accept strings with surrounding whitespace removed and case
normalized. Unknown selectors raise `ValueError` before calling Fortran.

`SolverResult.status` is the native numerical completion code. Other native
fields are attributes and are also available in the read-only `values` mapping.
Logical fields are Python booleans. For traditional root/minimization results,
`flag` and `method` are decoded native text labels. Bracket-expansion records
have their native endpoint, objective-value and work-count fields; they do not
gain invented text labels. `success` uses the native success/convergence flag.
Results are immutable and can be pickled.

Readonly, strided and nonnative-endian input vectors are accepted through the
existing NumPy transport. Masked inputs and incorrectly ranked arrays are
rejected. Distinct input buffers must not overlap. Python callback exceptions
are raised after the foreign call returns; they are not unwound through Fortran.
Independent calls and callback reentry are supported by the GNU development
shared-library build's `-frecursive` setting.

The raw generated groups, `api.scalar_roots` and `api.scalar_minimize`, retain
integer selectors, integer logical fields and `ArrayResult(status, outputs)`.
Use `ScalarSolvers(raw_api)` when constructing the facade separately.

## C contracts

Include [scifort_generated_scalar_roots.h](../include/scifort_generated_scalar_roots.h)
or [scifort_generated_scalar_minimize.h](../include/scifort_generated_scalar_minimize.h).
Symbols use `scifort_scalar_roots_<method>_f64` and
`scifort_scalar_minimize_<method>_f64`. Arguments are interoperable `double`,
`int`, explicit-length contiguous vectors, output pointers and scalar function
pointers. No Fortran derived type, logical value, character representation,
allocatable result or array descriptor crosses the boundary.

Callbacks have signature `double callback(double x, void *context)`. Contexts
may be null. Callback/context lifetimes cover the call; neither is retained.
A null required callback returns adapter status 9. Null optional derivative
callbacks represent absent native arguments. Presence flags for ordinary
optional arguments must be zero or one; payload values are ignored when absent.

All scalar output pointers, including both status pointers, must be valid and
non-null. Supply valid array storage for each declared extent, using a valid
dummy address for an empty or absent vector. Nonempty buffers must not overlap;
scalar outputs must not alias other arguments. These are caller obligations;
explicit-shape adapters do not validate arbitrary pointer addresses.

The final `status` argument describes adapter errors: zero means transport and
record projection succeeded; 9 means invalid flags, extents, selectors, a
missing required callback or an unrecognized record label. The separate
`native_status` output carries the native numerical completion code. A nonzero
native status still publishes the native last iterate, counters and other
reviewed result fields. Native status meanings depend on the routine; for
example, -1 means a sign error for a traditional root solver and a search limit
for bracket expansion.

Pre-call validation errors leave scalar result outputs unchanged. If record
projection fails after native execution, record outputs retain their initialized
zero values and adapter status is 9. Always inspect adapter status first.
Native solver failures are not adapter failures. Python's facade raises for an
adapter failure and returns a `SolverResult` for numerical failure.

Input and result method codes are stable within each group:

| Code | Root method | Minimum method |
| ---: | --- | --- |
| 0 | Blank/automatic | Blank/automatic |
| 1 | `bisect` | `bounded` |
| 2 | `brentq` | `brent` |
| 3 | `brenth` | `golden` |
| 4 | `ridder` | - |
| 5 | `toms748` | - |
| 6 | `newton` | - |
| 7 | `secant` | - |
| 8 | `halley` | - |

For result `flag_code`, 0 means `converged`, -2 `convergence error`, -3
`value error`, and -5 `invalid input`. Code -1 means `sign error` in root
results and `bracket error` in minimization results. Logical result codes are
zero/one. Blank result method labels are preserved for native early failures.

## Generation, validation and remaining work

Policies are in `bindings/cabi_config/forwarding/scalar_roots.json`,
`bindings/cabi_config/forwarding/scalar_minimize.json`, and the corresponding
C manifests. [`tools/cabi_generator`](../tools/cabi_generator/README.md) generates
the Fortran forwarding adapters, explicit-shape C adapters and raw Python groups.
The Python facade supplies project-specific labels and result conventions.

Focused tests compare 46 ordinary, option-selection and failure calls against
direct native Fortran records, including native text labels. They also check
SciPy references, nonfinite objectives, callback errors, optional derivatives,
empty arrays, layouts, nested/concurrent calls, immutable results, and strict
C11/C++11 clients. The native procedure-documentation edits preserve the
numerical syntax trees.

This batch does not cover native elementwise refinement, vectorized/broadcast
or typed-argument solver families, or callbacks receiving iteration-state
records. Those remain part of the interface work. Broader multidimensional
optimization is also separate from these scalar adapters.
