# Schur and generalized Schur interfaces

Fifteen reviewed manifests generate 18 native methods: three real/complex Schur
overloads, real-to-complex factor conversion, five generalized Schur overloads,
five ordered generalized Schur overloads, two copied-factor ordering bridges,
and two real-pencil eigenvalue/checking helpers. Numerical implementations and
existing backend provenance are unchanged.

Generated contracts cover [real Schur/conversion](schur_real_shapes.md),
[real-input complex Schur](schur_real_complex_shapes.md),
[complex Schur](schur_complex_shapes.md), [real QZ](qz_real_shapes.md),
[RR](qz_rr_shapes.md), [RC](qz_rc_shapes.md), [CR](qz_cr_shapes.md) and
[CC](qz_cc_shapes.md) complex QZ, [real ordered QZ](ordqz_real_shapes.md),
[RR](ordqz_rr_shapes.md), [RC](ordqz_rc_shapes.md), [CR](ordqz_cr_shapes.md) and
[CC](ordqz_cc_shapes.md) complex ordered QZ, and copied
[real](schur_factors_real_shapes.md)/[complex](schur_factors_complex_shapes.md) factors.

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[-2., .1], [0., 3.]])
b = np.eye(2)
t, z = api.linalg.schur(a)
tc, zc, count = api.linalg.schur(a, output='complex', sort='lhp')
aa, bb, q, z = api.linalg.qz(a, b)
ordered = api.linalg.ordqz(a, b, sort='lhp', return_info=True)
custom = api.linalg.ordqz(a, b, sort=lambda alpha, beta: (alpha/beta).real < 0)
copied = api.linalg.ordqz_factors(aa, bb, q, z, sort='lhp', return_info=True)
```

Schur factors satisfy `A = Z T Z^H`. Real output is quasi-upper-triangular, with
real 1x1 and conjugate-pair 2x2 blocks; complex output is upper triangular.
`rsf2csf(t,z)` converts real factors without recomputing a Schur decomposition.
Its native implementation requires matching square factors; it has no order-40
guard. The decomposition methods require finite square matrices of order `0..40`.
Zero order returns empty factors. There is no implicit batching or broadcasting.

`schur(a)` selects real output for real input and complex output for complex input.
`output='complex'` requests the native real-input/complex-output overload as needed.
Complex input retains complex output even with `output='real'`. Without sorting,
the return is `(t,z)`; supplying `sort` adds the selected count `(t,z,sdim)`.
Built-in regions are `'none'`, `'lhp'`, `'rhp'`, `'iuc'` and `'ouc'`. Their endpoint
and real-pair behavior remain native contracts.

Generalized factors satisfy `A = Q AA Z^H` and `B = Q BB Z^H`. For real input
pairs, the default `output='real'` uses the attributed native real QZ backend;
`output='complex'` uses the complex pencil backend. Mixed real/complex input pairs
select the corresponding native overload and return complex factors. `qz`
returns `(aa,bb,q,z)`. `ordqz` returns `(aa,bb,alpha,beta,q,z)`, matching the shared
SciPy ordering. Homogeneous eigenvalues are `(alpha,beta)`; retain them instead of
dividing when beta is zero. Real QZ returns complex alpha and real beta; complex
QZ returns complex alpha and beta. Indeterminate or singular pencils may fail.

The native `method` control is a **SciFort extension**. Complex QZ supports
`'auto'`, `'iterative'` and `'inverse'`; real QZ supports `'auto'` and `'iterative'`.
No missing backend is substituted by Python. `return_info=True` is a **SciFort
extension** returning `GeneralizedSchurResult(aa,bb,q,z,alpha,beta,sdim)`; unordered
QZ has `sdim=None`. Ordered methods default to `'lhp'`.

`ordqz_factors` is a **SciFort extension** operating on copies of an existing valid
factorization. Native APIs accept INOUT factors; the reviewed integration bridge
copies separate inputs before calling them. All explicit-shape Fortran/C wrappers
are still generated. Caller input arrays remain unchanged. Default results are
`(aa,bb,q,z)`; `return_info=True` returns `OrderedFactors(aa,bb,q,z,sdim)`. Real
ordering preserves whole 2x2 blocks. The helper methods `real_qz_eigenvalues`
and `real_qz_check` are **SciFort extensions**: the former returns alpha/beta from
real factors, and the latter raises if the native reconstruction/structure check
fails. These two helpers have no native order-40 guard. All their matrices must
have matching square shapes; extraction outputs have the corresponding length.

## Custom selectors

A callable `sort` uses the existing native callback convention:

| Operation | Python arguments | Result |
| --- | --- | --- |
| Schur | one Python complex eigenvalue | bool or NumPy bool_ |
| Ordered QZ/factors | Python complex alpha and beta | bool or NumPy bool_ |

The scalar convention is a **SciFort extension** relative to SciPy's real-Schur
two-component and generalized vectorized selector conventions. Selectors must
handle homogeneous beta zero when applicable. Python exceptions are deferred
until native return and re-raised with original identity; caller-owned outputs
are protected. A nonboolean Python result raises TypeError. Same-method native
reentry/concurrent execution has not been established by these integration tests.

Raw generated methods accept `selector=None`; C accepts a null selector function
pointer. This preserves actual native OPTIONAL absence and built-in selection.
Other C arguments, including method/sort enums, remain explicit. The predicate
generator is project independent and the compiled transport tests use no SciFort
numerical module.

## C and buffer contracts

The generated groups are `schur_real`, `schur_real_complex`, `schur_complex`,
`qz_real`, the four `qz_rr/rc/cr/cc` groups, `ordqz_real`, the four
`ordqz_rr/rc/cr/cc` groups and `schur_factors_real/complex`. C headers and shape
tables are generated from the corresponding manifests under `bindings/cabi_config`.
All arrays use caller-owned contiguous column-major buffers. Every array pointer
must be valid, nonnull and nonoverlapping, including empty arrays; Python
convenience methods separate overlapping read-only inputs. Scalar output pointers
must also be valid. Complex buffers contain interleaved real/imaginary doubles;
neither Fortran complex/logical layouts nor descriptors cross the ABI.

Predicate callbacks return C int and receive one or two pairs of real/imaginary
doubles by value, followed by a borrowed context pointer. Return exactly 0 false
or 1 true. Other decisions return configured status 9, suppress subsequent
callbacks and preserve outputs. Callback/context lifetimes cover the synchronous
call; neither is retained. Context may be null and may be mutated. Foreign
exceptions must never unwind through Fortran.

Sort enums are 0 none, 1 lhp, 2 rhp, 3 iuc and 4 ouc. Method enums are 0 auto,
1 iterative and, on complex backends only, 2 inverse. Invalid extents/enums return
status 9 before native execution and preserve outputs. Complex output matrices
publish only on native success. Other native failure output behavior is retained;
solutions with nonzero status are invalid. Callback failures protect all staged
outputs, including selected counts and real factors. Homogeneous values and
selected counts are required C outputs where the native arguments are optional.
Capacity, aliasing and pointer validity remain caller obligations.

## Validation

The focused test builds the generated dependency closure with GNU Fortran/GCC/G++
17.0.0 20261129 (experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 on
Windows. Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. Strict
clients use `-std=c11`/`-std=c++11 -Wall -Wextra -Werror`.

Checks include all 18 methods, reconstruction/unitarity/structure, real blocks,
mixed categories, homogeneous/infinite eigenvalues, built-in and custom selection,
callback failures, shape/option/limit rejection, empty inputs, copied ownership,
native/C comparisons and strict C/C++ clients. Six original native Schur/QZ
programs retain their assertions. AST review preserves executable statements,
imports, signatures and expanded declarations across four documented native
modules. The full final-state `fpm test` remains required before merge/release.

All ten focused methods passed in checked and optimized profiles on December 11,
2026. The focused build contains 37 sources and the production plan 1,024.
All 1,631 pipeline artifacts passed freshness checking. Static review preserved
326 existing individual C headers and 4,455 generated Python method signatures.
The example calculations were executed with the focused compiled owner, without
linking unrelated API groups. The independent generator transport fixtures also
passed checked/optimized C11/C++11/Python tests, including null selectors,
invalid decisions, mixed callback signatures, nested calls and concurrent calls.
The broad generator run passed 240 of 241 tests and exposed a malformed-signature
validation regression. Its correction and final predicate declaration cleanup
passed all five affected callback test methods. No all-pass final-state generator
suite is claimed by that broad run.

Run focused profiles from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_schur_qz_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_schur_qz_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```
