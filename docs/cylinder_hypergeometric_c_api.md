# Parabolic-cylinder and complex hypergeometric interfaces

This batch adds 15 generated C interfaces and matching Python methods. It wraps
existing numerical procedures and leaves their algorithms unchanged. Sequence
sizing is implemented in SciFort's Python layer; the reusable generator needs
no special-function-specific rules or implementation changes.

| Python group | Methods | Results |
| --- | --- | --- |
| `parabolic_cylinder_values` | `pbdv`, `pbdv_array` | D value `d`, x derivative `dprime` |
| `parabolic_cylinder_values` | `pbvv`, `pbvv_array` | V value `vv`, x derivative `vprime` |
| `parabolic_cylinder_values` | `pbwa`, `pbwa_array` | W value `w`, x derivative `wprime` |
| `parabolic_cylinder_values` | `pbdv_seq`, `pbvv_seq`, `pbdn_seq` | Raw checked sequences and first derivatives |
| `complex_hypergeometric_values` | `hyp0f1`, `hyp1f1`, `hyp2f1`, and their `_array` variants | Complex `value` |
| `parabolic_cylinder_sequences` | `pbdv_seq`, `pbvv_seq`, `pbdn_seq` | Python sequence helpers that compute exact output lengths |

The sequence helper methods reuse the three raw C interfaces; they introduce no
additional C symbols. Real hypergeometric functions, including `hyperu`, remain
available through the existing `api.special` interfaces. The native library has
no complex `hyperu` overload, so this batch adds none.

## Scalar and paired-array contracts

Scalar D/V/W methods accept two real scalars and return two scalar NumPy output
arrays in an `ArrayResult`. Their bulk methods accept equal-length real arrays,
with both outputs of shape `(count,)`. Parameters and evaluation points are
paired element by element; no NumPy broadcasting occurs. Empty bulk inputs are
valid and evaluate no elements.

Complex hypergeometric methods retain native real parameter types and ordering:
`hyp0f1(v,z)`, `hyp1f1(a,b,z)` and `hyp2f1(a,b,c,z)`. Scalar-point methods use
scalar real parameters, a length-one complex input array, and a length-one
complex output array. Bulk methods require all parameters and `z` to be arrays
of the same length, and return `value` with that length. Real parameter poles,
cancelled/terminating cases, complex branches and nonfinite numerical behavior
are inherited from the native implementation.

`pbwa` retains the native compatibility domain `abs(a) <= 5` and `abs(x) <= 5`.
Outside that domain it returns native NaNs with call status zero. D/V order and
argument behavior likewise retain native NaN/infinity semantics.

## Sequence sizes and ordering

For real-order `pbdv_seq(v,x)` and `pbvv_seq(v,x)`, a valid order is finite with
`abs(v) <= 100000`. The native convention is:

```text
n = int(v)                         # truncate toward zero
n1 = max(n, 1)
count = n1 + 1
start = modulo(n1 + v - n, 1)
returned orders = start, start+1, ..., start+n1
```

This also defines negative requests: they produce two orders beginning at the
wrapped fractional start, rather than a descending negative-order sequence.
For example, `v=-2.7` produces orders approximately `0.3` and `1.3`.
Both native output arrays have shape `(count,)`, with lower bound one. They are
`dv`/`dpdx` for D, and `vv`/`vp` for V. Invalid orders return native status one
and empty native allocations.

For complex `pbdn_seq(n,z)`, `n` is an integer in `0..100000`, and the result
length is `max(n,1)+1`. Outputs `dn` and `dpdz` contain D values and z derivatives
for orders `0..max(n,1)`. Thus `n=0` still returns both order zero and order one.
The raw method takes `z` as a length-one complex array. The Python sequence
helper accepts a scalar real or complex `z` and packs it for the raw method.

The raw Python sequence methods expose a keyword `count`, defaulting to two.
Supply the exact native length when using them directly. The public sequence
helper computes it automatically, validates orders before allocation, and
supports the same `out` mapping:

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
out = {"dv": np.empty(4), "dpdx": np.empty(4)}
result = api.parabolic_cylinder_sequences.pbdv_seq(3.5, 0.7, out=out)
assert result.status == 0
assert result.outputs["dv"] is out["dv"]

complex_result = api.parabolic_cylinder_sequences.pbdn_seq(4, 0.3 + 0.2j)
assert complex_result.outputs["dn"].shape == (5,)

values = api.complex_hypergeometric_values.hyp1f1_array(
    np.ones(2), np.ones(2), np.array([0.3 + 0.2j, -0.4j]))
assert values.status == 0
```

The integration tests exercise the same methods, ownership assertions and
output-size rules against locally compiled interfaces.

## C layout, statuses and ownership

The generated adapters use explicit-shape arrays of C-interoperable types,
explicit lengths, and caller-owned output buffers. Complex arrays use adjacent
binary64 real/imaginary pairs, with physical Fortran shape `(2,count)` or
`(2,one)`. Arrays are contiguous and column-major. All pointers must be valid
and non-null, including empty arrays; buffers must not overlap.

- Status zero means a valid call, including native numerical NaNs/infinities.
- Status one rejects invalid extents, inconsistent bridge shapes, invalid
  native sequence orders, or scalar complex container lengths other than one.
- Status three means the requested sequence buffer length does not match a
  successful native allocation, or a native result is missing. Every selected
  sequence allocation is validated before either output is copied.

Nonzero native sequence status and allocation-shape failures preserve both
caller output buffers. Python's sequence helper raises `TypeError`/`ValueError`
for invalid orders before calling C; the raw methods expose native statuses.
Python validates exact output shapes, binary64/complex128 dtype, native byte
order, writable aligned contiguous storage, and aliasing. Input arrays are
converted as needed. Complex outputs are published only on status zero.

## Sources and generated contracts

- [Native parabolic-cylinder implementation](../src/special/parabolic_cylinder.f90)
- [Native hypergeometric implementation](../src/special/hypergeometric.f90)
- [Parabolic-cylinder bridge](../src/c_api/parabolic_cylinder_values_bridge.f90)
- [Complex hypergeometric bridge](../src/c_api/complex_hypergeometric_values_bridge.f90)
- [Parabolic-cylinder shape contracts](parabolic_cylinder_values_shapes.md)
- [Complex hypergeometric shape contracts](complex_hypergeometric_values_shapes.md)
- [Parabolic-cylinder C header](../include/scifort_generated_parabolic_cylinder_values.h)
- [Complex hypergeometric C header](../include/scifort_generated_complex_hypergeometric_values.h)
- [Python sequence sizing](../bindings/python/scifort/parabolic_sequences.py)

The native sequence declarations now document successful shapes and dimension
definitions. No constrained private assumed-shape dummy arrays occur in either
numerical module; hypergeometric numerical source is unchanged.

## Validation

Six integration tests pass in each checked and optimized build. Coverage includes
all 15 native/C interfaces, independent C11/C++11 clients, SciPy scalar and bulk
values and first derivatives, finite-difference derivatives, complex conjugation
and exponential identities, empty calls, nonfinite inputs, wrong sizes,
transactional sequence errors, caller buffers, and sequence sizing boundaries.
Complex integer-order D sequences are independently checked using NumPy's
probabilists' Hermite polynomials and the D derivative identity.

Five existing native regression programs run with their assertions unchanged:
parabolic-cylinder, hyp0f1, hyp1f1, hyp2f1 and hyperu. The latter is included
because D evaluation calls it. Focused builds compile the parabolic-cylinder
and hypergeometric modules and their required Bessel modules against unchanged
cached dependencies; they also compile both bridges and adapters. This bounds
the test scope without rerunning unrelated numerical modules.

Local Windows compiler: Equation gfortran/gcc/g++ 17.0.0 20260510 (experimental),
Python 3.13.3, NumPy 2.2.6, SciPy 1.15.3, fparser 0.2.5. Debug flags:
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags: `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.

Exact local CMD integration commands:

```bat
set SCIFORT_CYLINDER_PYTHON=%CD%\build\cylinder-work\python\_generated.py
set SCIFORT_CYLINDER_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_cylinder_hypergeometric_c_api.py -v
set SCIFORT_CYLINDER_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_cylinder_hypergeometric_c_api.py -v
set SCIFORT_CYLINDER_PYTHON=
set SCIFORT_CYLINDER_BASELINE=
```

These cache directories describe the local run. Without the overrides the test
uses the normal complete binding-library build helper. A final consistency
check covers all 1080 generated artifacts:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The generator implementation and numerical bodies are unchanged, so its full
unit suite and full `fpm test` were not rerun. Linux/macOS validation was not
performed. A scoped source audit, source/header ASCII, Fortran line lengths,
local links, retained notices, native executable-text equality and the final
diff are checked. The historical whole-project inventory is not regenerated.

The final scoped audit reports 15 configured interfaces and zero source-
inspection errors. Its two unresolved exports are the existing native integer
status constants. Focused Python metadata/runtime match the final generated
repository bindings.
