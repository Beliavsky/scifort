# State-dependent sparse ODE Jacobian interfaces

Real BDF/Radau and complex BDF accept state-dependent sparse Jacobians through
generated C and Python interfaces. The existing real and complex solver C
constructors retain their signatures. New additive constructors accept a callback
that returns an owned CSC record, allowing its stored structure and number of
nonzeros to change at every invocation.

## Python

`jac_sparse` is a **SciFort extension** to `api.integrate.solve_ivp`. Supply a
callable `jac_sparse(t,y,*args)` returning an object with `tocsc(copy=True)`, such
as a SciPy sparse matrix/array. It is mutually exclusive with `jac`. Input `y`
is an independent read-only NumPy copy; retaining it is safe. Sparse conversion
copies the matrix, sums duplicate entries and sorts row indices without changing
the caller's object. CSC indices are converted from zero-based Python to
one-based native storage. Existing dense `jac` callbacks remain unchanged.

```python
import numpy as np
from scipy.sparse import diags
from scifort import Scifort

api = Scifort()
rate = -np.arange(1, 4, dtype=float)
with api.integrate.solve_ivp(lambda t, y: rate*y, (0, 1), np.ones(3),
                           method="BDF", jac_sparse=lambda t, y: diags(rate),
                           rtol=1e-8, atol=1e-11) as result:
    assert result.success, result.message
    assert np.allclose(result.y[:, -1], np.exp(rate), rtol=1e-6)
```

Advanced callbacks may return a new raw `csc_make(...).outputs['handle']` from
the corresponding real or complex group of the same loaded library. Successful
transfer detaches that Python owner, which then reports `closed=True`. Return
an independent record on each invocation; never return an alias or a retained
result owner. Wrong type/library, closed owners and ordinary Python exceptions
are rejected with cleanup before the original exception is raised in Python.

Native structural/finite-value validation remains authoritative. Invalid CSC
candidates produce a solver result with `success=False`; transport failures
raise instead. No callback result is retained by the solver bridge: its fields
are copied into the native Jacobian and its temporary record is released.

## Generated C entry points

Each row below exists for both `P=ode` and `P=complex_ode`. The corresponding
raw Python group exposes the method in the second column.

| C symbol | Raw method | Operation |
| --- | --- | --- |
| `scifort_P_solve_sparse_f64` | `solve_sparse` | Create a solver result with an owned CSC callback |
| `scifort_P_csc_make_f64` | `csc_make` | Copy an unvalidated candidate record |
| `scifort_P_csc_info_f64` | `csc_info` | Query dimensions, independent buffer lengths and native validity |
| `scifort_P_csc_arrays_f64` | `csc_arrays` | Copy the three exact candidate buffers |
| `scifort_P_csc_release_f64` | `csc_release` | Release a record and null its owner slot |

Use the [real header](../include/scifort_generated_ode.h) and
[complex header](../include/scifort_generated_complex_ode.h) for exact argument
ordering. These are generated from the [real manifest](../bindings/cabi_config/ode.json)
and [complex manifest](../bindings/cabi_config/complex_ode.json), alongside raw
Python methods and [real](ode_shapes.md)/[complex](complex_ode_shapes.md) shape reports.

Set `jac_mode=4` in the new constructor. Other modes retain their old meanings;
the original constructors reject mode 4. All foreign callbacks remain required
even when an option does not use them. Unused callbacks may return an error if
called. Each callback context is independent, borrowed and may be null.

The sparse callback has this signature for both real and complex solvers:

```c
int sparse_fun(double t, int n, const double *y, void **owner, void *context);
```

`y` contains `n` real doubles for a real solve and `2*n` interleaved
real/imaginary doubles for a complex solve. It is borrowed and read-only.
`*owner` is null on entry. Return zero with a new independent nonnull CSC record
of the matching type. Ownership transfers to the native consumer; do not release
or reuse the pointer afterwards. A nonzero return or null result fails the call
with status 8, suppresses subsequent foreign callbacks, releases any candidate
record returned on failure and preserves the caller's existing outer owner slot.
Never unwind a language exception through C/Fortran.

Candidate dimensions and all three buffer lengths are independent inputs to
`csc_make`; invalid candidates are deliberately copyable. A native-valid CSC has
nonnegative row/column counts, `size(indptr)=ncols+1`, `size(indices)=size(data)`,
one-based monotone column pointers spanning `1..nnz+1`, strictly increasing valid
row indices within each column and finite values. Empty matrices are permitted
by the record validator. A solver Jacobian must additionally have shape `(n,n)`.
`csc_info` returns each exact buffer length, including for invalid candidates.
`csc_arrays` requires those lengths exactly. Raw Python callers pass them as
`c=pointer_count`, `i=index_count`, `z=data_count`. Complex values use an explicit
leading component axis in C and native complex arrays in Python.

All buffers, including empty buffers, require valid nonnull addresses. Arrays
use contiguous column-major storage and must not overlap. Record status codes
are 0 for success, 1 for copy-length mismatch, 5 for null record queries and 6
for outer-record allocation failure. Generated invalid extents return 9.
Destruction accepts null and returns 0. Status 6 does not promise recovery from
every internal allocation failure in the existing native constructors.

## Validation

The independent generator fixture covers all four real/complex vector/matrix
input forms, variable record sizes, exact exception identity, failure cleanup,
outer-owner preservation, transfer/republication, wrong type/library, nested calls
and concurrent transfers. Test-only allocation counts must return to zero.

The consuming fixture checks native-valid empty records, invalid candidates with
independent lengths, real BDF/Radau and complex BDF with Robertson Jacobian
structure changing from two to seven entries, SciPy/analytic agreement, native/C
exact result agreement, strict C11/C++11 clients, partial callback failures,
null results, read-only retained inputs, nested solves and concurrent contexts.
Existing real and complex solver interface tests cover the original constructors.

CMD commands:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_sparse_ode_c_api test_ode_c_api test_complex_ode_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_sparse_ode_c_api test_ode_c_api test_complex_ode_c_api -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_owned_output_callbacks.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked Fortran uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 use `-Wall -Wextra -Werror`. The focused consuming closure contains
28 production sources; native integration/factorization implementations are
unchanged by this batch. These checks do not establish complete SciFort interface
coverage. The full final-state suite remains required before release/merge.

Local validation used Windows, GNU Fortran/GCC/G++ 17.0.0 experimental 20261129,
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. All 29 consuming tests passed in
each profile: seven sparse tests plus 22 existing real/complex ODE tests.
The two independent owned-result generator tests passed in checked and optimized
compiled fixtures, including late callback failures and outer-owner cleanup.
All 16 previous solver C declarations compare unchanged; ten new symbols are
additive. No Linux/macOS execution is claimed by these local checks.

The full generator regression suite passed all 214 tests. The focused ownership
fixture was rerun after adding late-failure assertions. This scope covers the
shared generator/runtime changes as well as the consuming solver integration;
the unchanged numerical modules are covered by the focused solver regressions.
