# Legendre and spherical-harmonic C and Python interfaces

The two project manifests expose 23 existing native entry points through
generated explicit-shape Fortran adapters, C headers and NumPy/ctypes classes.
The native recurrences and numerical behavior are unchanged.

| Python group | Methods |
| --- | --- |
| `associated_legendre_values` | `lpmv`, `legendre_p`, `assoc_legendre_p`, `sph_legendre_p`, `sph_harm_y`; their four derivative variants; four corresponding P/harmonic tables; `lqn`, `lqmn` |
| `complex_associated_legendre_values` | `legendre_p`, `assoc_legendre_p`, their derivative and table variants, `lqn`, `lqmn` |

The real group also returns complex spherical harmonics. The complex group
accepts `z` as a length-one complex array, including for scalar evaluations.
Real evaluation arguments and angles are scalars. These methods evaluate one
point per call; the table methods batch degrees, orders and derivatives.

## Shape and indexing contracts

Here `d = diff_n`, `n` is a degree or maximum degree, and `m` is an order or
maximum absolute order. Python defaults to `diff_n=0`, `branch_cut=2` and
`norm=False` wherever those options are present. C requires these inputs
explicitly. Every method returns an `ArrayResult` with `status` and `outputs`.

| Result | Python / logical Fortran shape | Meaning of zero-based indices |
| --- | --- | --- |
| Scalar `value` | `(1,)` | Element zero contains the value |
| P or spherical-Legendre derivatives `values` | `(d+1,)` | Derivative order |
| Spherical-harmonic derivatives `values` | `(d+1,d+1)` | Theta derivative, phi derivative |
| `legendre_p_all.values` | `(d+1,n+1)` | Derivative, degree |
| `assoc_legendre_p_all.values` | `(d+1,n+1,2*m+1)` | Derivative, degree, signed order |
| `sph_legendre_p_all.values` | `(d+1,n+1,2*m+1)` | Theta derivative, degree, signed order |
| `sph_harm_y_all.values` | `(d+1,d+1,n+1,2*m+1)` | Theta derivative, phi derivative, degree, signed order |
| `lqn.qn`, `lqn.qnd` | `(n+1,)` | Degree, starting at zero |
| `lqmn.qmn`, `lqmn.qmnd` | `(m+1,n+1)` | Nonnegative order, degree |

P/harmonic table storage orders the last axis as `-m,...,-1,0,1,...,m`.
In Python, order `k` therefore has index `k+m`. This preserves SciFort's
native allocation order; it differs from SciPy's all-table order convention.
Entries with absolute order greater than degree are zero. For harmonics,
entries whose theta and phi derivative orders sum to more than `d` are zero.
Derivatives are actual derivatives, without Taylor-factorial scaling.

Native allocated tables use lower bounds zero for derivative/degree axes and
`-m` for signed orders. C receives only contiguous column-major element storage,
with no lower-bound metadata, descriptors or allocation ownership. Complex
elements are adjacent doubles, real component first; a logical rank-four
complex table has physical Fortran shape `(2,d+1,d+1,n+1,2*m+1)`. The Python
layer packs and unpacks this layout into ordinary `complex128` arrays.

## Parameters and numerical behavior

- `lpmv(m,v,x)` uses integer order, real degree and a Ferrers argument in
  `[-1,1]`, including the Condon-Shortley phase.
- Associated P functions retain native branch conventions `branch_cut=2`
  (Ferrers) and `3` (exterior). In the real interface, nonzero orders outside
  the selected branch's real domain return NaN. `norm=True` selects the native
  spherical normalization; it does not add an azimuthal phase.
- Spherical functions use polar angle `theta` and azimuthal angle `phi`, in
  radians. The complex harmonic equals `sph_legendre_p(n,m,theta)*exp(i*m*phi)`.
- Q sequences return values and first derivatives with respect to `z` in
  separate buffers. The singular points `z=+1` and `z=-1`, branch behavior and
  nonfinite numerical results retain the native contract.
- This ABI limits integer degree/order magnitude to 32766, with nonnegative
  degrees/orders for tables and `0 <= diff_n <= 32766`. The conservative common
  bound keeps the existing Q recurrence's integer products within signed
  32-bit range. It is a transport safety limit, not a native Fortran API change
  or an accuracy claim for very large orders. Finite integral `lpmv` degrees
  with magnitude above 32766 are also rejected before native conversion.

## Status and caller-owned memory

Status zero means a valid call, including native NaN/infinity results. Status
one rejects unsafe integers, invalid extents/flags or a native invalid request.
An invalid scalar associated branch returns a native NaN with status zero;
an invalid branch in an associated table returns native status one.

All result arrays are allocated locally inside Fortran and validated together
before publication. Nonzero native status preserves the caller's result
buffers. Missing or incorrectly shaped native allocations return status three
and also preserve them. A real scalar container extent other than one produces
status three; a complex input container length other than one produces status
one. Output arrays must have the exact shape, binary64 or complex128 dtype,
native byte order, writable aligned contiguous column-major storage, and must
not overlap inputs or other outputs. Python validates these requirements for
explicit `out` buffers and converts ordinary input arrays as needed.

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
out = np.empty((3, 3, 5, 7), dtype=np.complex128, order="F")
result = api.associated_legendre_values.sph_harm_y_all(
    4, 3, 0.7, 0.4, diff_n=2, out={"values": out})
assert result.status == 0
assert result.outputs["values"] is out
y_4_minus_2 = out[0, 0, 4, 1]  # order index -2 + 3
```

The example uses the existing library loader; the integration tests execute
the same table call and ownership assertions with the local compiled DLL.

## Source and generated contracts

- [Native implementation](../src/special/associated_legendre.f90)
- [Real/harmonic bridge](../src/c_api/associated_legendre_values_bridge.f90)
- [Complex bridge](../src/c_api/complex_associated_legendre_values_bridge.f90)
- [Real/harmonic shapes](associated_legendre_values_shapes.md)
- [Complex shapes](complex_associated_legendre_values_shapes.md)
- [Real/harmonic C declarations](../include/scifort_generated_associated_legendre_values.h)
- [Complex C declarations](../include/scifort_generated_complex_associated_legendre_values.h)

The generic generator supports rank-four numeric subroutine input/output arrays
and positive-integer affine dimensions such as `2*m+1`. Optional arrays remain
real rank one through three. No SciFort routine names or recurrence-specific
logic were added to the reusable generator.

## Validation

The focused integration module checks all 23 native/C paths, independent C11
and C++11 clients, SciPy scalar values/derivatives, signed-order and derivative
indexing, complex packing, Q tables, caller buffers and invalid requests. It
also runs the four existing associated-Legendre/P/Q regression programs with
their assertions unchanged. Numerical source edits are comments only.

The complex derivative output of the installed SciPy 1.15.3 `lqmn` was
inconsistent in this environment. The test instead checks complex Q derivatives
against centered differences of SciPy's Q values, with a separate finite-
difference tolerance; real derivatives are compared directly. Native/C equality
is checked independently for both complex Q outputs.

Local compiler: Equation gfortran/gcc/g++ 17.0.0 20260510 (experimental),
Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3, fparser 0.2.5. Debug flags:
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags: `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

Exact local CMD integration commands:

```bat
set SCIFORT_LEGENDRE_PYTHON=%CD%\build\legendre-work\python\_generated.py
set SCIFORT_LEGENDRE_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_associated_legendre_c_api.py -v
set SCIFORT_LEGENDRE_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_associated_legendre_c_api.py -v
set SCIFORT_LEGENDRE_PYTHON=
set SCIFORT_LEGENDRE_BASELINE=
```

These cache paths describe the local run. The focused harness compiles the
native associated-Legendre source, its missing hypergeometric/Bessel dependency
modules, both bridges and both adapters against unchanged cached dependencies.
Without the overrides the test uses the normal binding-library build helper.

The reusable generator's complete independent unit suite is run because shared
generation code changed. Its synthetic affine/rank-four fixture also compiles
real, integer and complex C/Python clients in checked and optimized builds.
Full numerical `fpm test` and Linux/macOS checks are not run for this bounded
transport change; affected native regressions and integration paths are checked.

All six integration tests passed in each profile, and all 168 generator tests
passed. The final pipeline consistency check covers 1072 artifacts. A scoped
source/ABI audit reports 23 configured interfaces and zero source-inspection
errors; the two unresolved exports are the native integer status constants.
The historical whole-project API inventory was not refreshed.

```bat
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Native declarations and executable text were compared after removing comments;
no difference remained. Source/header ASCII, Fortran line lengths, new local
links, retained notices and the final diff were checked. Focused Python metadata
and runtime match the generated repository bindings.
