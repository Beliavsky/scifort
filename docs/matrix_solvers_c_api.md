# Matrix trigonometric functions and equation solvers

Eight reviewed manifests generate 22 existing numerical overloads and three
compiled native-limit getters. All numerical work remains in Fortran.

| Native methods | Real/complex overloads |
| --- | ---: |
| `sinm`, `cosm`, `tanm`, `sinhm`, `coshm`, `tanhm` | 12 |
| `solve_sylvester` | 2 |
| `solve_continuous_lyapunov`, `solve_discrete_lyapunov` | 4 |
| `solve_continuous_are`, `solve_discrete_are` | 4 |

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[-1., .1], [0., -2.]])
b = np.array([[1.], [.5]])
q = np.eye(2)
r = np.eye(1)
sine = api.linalg.sinm(a)
lyapunov = api.linalg.solve_continuous_lyapunov(a, q, method='schur')
care = api.linalg.solve_continuous_are(a, b, q, r, return_info=True)
dare = api.linalg.solve_discrete_are(a / 5, b, q, r)
state_limit = api.matrix_limits.riccati_max_states()
```

Convenience methods accept numeric rank-two inputs, select real/complex native
overloads, and return NumPy arrays. Any complex coefficient, right-hand side or
optional descriptor/cross cost selects the complex path. Input layout and byte
order are normalized by the generated runtime. Reused read-only inputs are copied
apart where needed to satisfy the raw nonoverlapping-buffer contract. There is
no implicit batching or broadcasting. Native nonzero statuses raise `LinAlgError`;
shape/type errors are rejected before entering native code when detectable.

The trigonometric methods require finite square order `1..40`. Tangent and
hyperbolic tangent require nonsingular cosine and hyperbolic cosine respectively.
The native paired Taylor/scaling methods and their convergence behavior are
unchanged; SciPy's implementation is used only as a test reference.

## Matrix equations

The solved equations use `H` for conjugate transpose:

| Method | Equation | Shapes |
| --- | --- | --- |
| `solve_sylvester(a,b,q)` | `A X + X B = Q` | A `(m,m)`, B `(n,n)`, Q/X `(m,n)` |
| `solve_continuous_lyapunov(a,q)` | `A X + X A^H = Q` | A/Q/X `(n,n)` |
| `solve_discrete_lyapunov(a,q)` | `X - A X A^H = Q` | A/Q/X `(n,n)` |

All orders must be positive and coefficients finite. The optional `method` is
`'auto'`, `'direct'` or `'schur'`. Native auto selects the direct Kronecker solve
when the number of unknowns is at most 400, otherwise Schur. Direct requires
`m*n<=400` for Sylvester and `n*n<=400` for Lyapunov; Schur requires each matrix
order at most 40. Singular equations and nonconvergence remain reported errors.

Method selection for Sylvester/continuous Lyapunov, and discrete `'auto'`/`'schur'`,
are **SciFort extensions**. The discrete Python default `method=None` means native
auto. SciPy's `'bilinear'` method is not provided by these native interfaces.

## Generalized Riccati equations

For state order `n` and control count `m`, A/Q/X/E have shape `(n,n)`,
B/S `(n,m)` and R `(m,m)`. Native limits are `1<=n<=20` and `m>=1`.
E defaults to identity and S to zero. E must be nonsingular, Q/R Hermitian,
and R positive definite; Q represents the native state-cost matrix. Existence of
a stabilizing solution and native convergence remain requirements.

CARE solves:

```text
E^H X A + A^H X E - (E^H X B + S) R^-1 (B^H X E + S^H) + Q = 0
```

DARE solves:

```text
A^H X A - E^H X E
  - (A^H X B + S) (R + B^H X B)^-1 (B^H X A + S^H) + Q = 0
```

Both accept optional `e`, `s`, `max_iter` and `tol`. None preserves native
absence/defaults. Current defaults are 100 iterations and tolerance `1e-11`;
limits/tolerances must be positive and tolerance finite. `max_iter`, `tol` and
`return_info=True` are **SciFort extensions**. The latter returns
`RiccatiResult(x,iterations,residual)` with the native normalized original-equation
residual. No SciPy `balanced` option is exposed. Tests compare well-conditioned
examples with SciPy using `balanced=False`; this does not establish parity in all
ill-conditioned or near-singular regimes.

## C ABI and generated contracts

The raw Python groups are `matrix_trig_real`, `matrix_trig_complex`,
`matrix_solvers_real` and `matrix_solvers_complex`. They return status-bearing
results and support caller-owned outputs. `matrix_limits` now includes eight
compiled native getters, adding:

| Getter | Current compiled value |
| --- | ---: |
| `matrix_equation_max_unknowns()` | 400 |
| `matrix_equation_schur_max_order()` | 40 |
| `riccati_max_states()` | 20 |

Getters read compiled parameters; Python does not copy their literal values.
All generated C array buffers are contiguous column-major, valid, nonnull and
nonoverlapping, including absent optional and empty buffers. Complex arrays use
interleaved real/imaginary doubles without exposing compiler complex layouts.
Optional E/S and iteration/tolerance flags are 0 absent or 1 present. Absent
arrays still require fully sized buffers but are not read. Method enums are
0 auto, 1 direct and 2 Schur. Invalid flags/enums/negative extents return status
9 before native execution and preserve outputs. Nonnegative candidate extents
are then subject to stricter native limits above.

Complex matrix outputs publish only on native success. Real buffers retain the
existing direct native output behavior and may be modified on failure; do not
read failed solutions. Riccati `iterations`/`residual` are required outputs at the
C boundary and retain native failure metadata when native execution occurs.
Memory capacity and pointer validity are caller obligations, not runtime checks.

Generated details: [real trigonometric](trigonometric_real_shapes.md),
[complex trigonometric](trigonometric_complex_shapes.md),
[real equations](matrix_equations_real_shapes.md),
[complex equations](matrix_equations_complex_shapes.md),
[real Riccati](riccati_real_shapes.md), [complex Riccati](riccati_complex_shapes.md),
[equation limits](matrix_equation_limits_shapes.md),
and [Riccati limits](riccati_limits_shapes.md).

## Validation

The focused tests compile the dependency closure and generated adapters with
GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental) on Windows, Python 3.13.3,
NumPy 2.2.6 and SciPy 1.15.3. Native algorithms are unchanged. AST review preserves
executable statements, imports, signatures and expanded declarations in all three
documented native modules, including private helpers.

Tests cover all overloads and three getters, exact native/C agreement including
present/absent Riccati options, strict C11/C++11 clients, SciPy reference values,
equation residuals, identities, shapes, limits, failure canaries/metadata and four
unchanged original native test programs. They exercise checked and optimized
profiles; reentry and other platforms are not established by these checks.

All ten focused methods and eleven dependent matrix-analysis methods passed in
both profiles on December 11, 2026. The focused build contains 31 sources; the
production source plan contains 1,007. All 1,571 generated artifacts passed
freshness checking. Static review preserved 318 existing individual C headers
and 4,430 generated Python method signatures. The example calculations were
executed with the focused compiled owner, without linking unrelated API groups.

Run from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_matrix_solvers_c_api test_matrix_analysis_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_matrix_solvers_c_api test_matrix_analysis_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. Strict clients
use `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`. The generator implementation is
unchanged from its complete 239-test passing run. A full final-state `fpm test`
remains required before merge or release.
