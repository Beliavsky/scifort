# Structured matrix interfaces

Seventy-five reviewed manifests generate C and Python adapters for 86 existing
native methods in fourteen structured-matrix modules. The generator supplies
explicit-shape Fortran wrappers, portable C headers and typed Python calls.
The Python convenience layer selects types and computes buffer geometry; all
matrix construction, solving and FFT arithmetic stays in native Fortran.

| Family | Native methods |
| --- | ---: |
| Hilbert and inverse Hilbert | 3 |
| Pascal and inverse Pascal | 4 |
| Hadamard | 4 |
| DFT | 1 |
| Companion and Fiedler companion | 12 |
| Fiedler distances | 6 |
| Hankel construction | 4 |
| Circulant construction and solving | 10 |
| Leslie | 10 |
| Helmert | 1 |
| Convolution matrix construction | 6 |
| Toeplitz, Hankel and convolution FFT products | 24 |
| Convolution output geometry | 1 |

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
h = api.linalg.hilbert(4)
p = api.linalg.pascal(4, kind="lower", exact=True)
c = np.array([2., 1., 0.])
x = api.linalg.solve_circulant(c, np.array([1., 2., 3.]))
y = api.linalg.matmul_toeplitz(c, np.ones(3))
k = api.linalg.convolution_matrix([1., 2., 3.], 4, mode="same")
```

Real and complex arithmetic uses binary64. Hadamard supports `int32`, `int64`,
`float64` and `complex128`. Exact Hilbert/Pascal inverses and Pascal matrices use
signed int64 and report native overflow; they do not return arbitrary-precision
Python integers. The native decimal-string methods `invhilbert_exact_decimal`,
`pascal_exact_decimal` and `invpascal_exact_decimal` remain deferred pending a
reviewed C string-buffer protocol.

Integer companion, Fiedler and convolution overloads use C int, checked against
the native default integer kind by the generated adapter. Values outside this
width are rejected before execution. Scalar integer Leslie has int32 and int64
variants. Native Leslie batches have real/complex variants; integer batch inputs
therefore select real arithmetic. Integer Fiedler distances that do not fit the
result kind return status 4 and zero the native result, including batch failures.

Companion, Fiedler and convolution constructors accept native leading batches:
`(batch, coefficients)` or `(batch, n)`, producing `(batch, rows, columns)`.
Leslie supports matching or singleton leading input batches. These are the
reviewed native batch layouts; arbitrary NumPy broadcasting is not performed.
Mixed real/complex Hankel, Leslie, circulant solves and FFT products
select the matching native overload.

`solve_circulant` accepts a vector or matrix right-hand side. Python `baxis` and
`outaxis` are zero-based, accept equivalent negative axes, and are converted to
native one-based values. `singular="raise"` and `singular="lstsq"`, optional
`tol` and `check_finite` retain native behavior. Absent tolerance is forwarded
as actual Fortran absence.

For Hankel construction an absent last row gives a zero tail. An absent
Toeplitz row follows the native conjugate-row convention and requires a square
operator. An absent Hankel product row likewise gives a square zero-tail operator.
Rectangular Hankel products require an explicit row. Tuple inputs
`(c,r)` supply explicit rows for either product. Native FFT products avoid
constructing dense matrices. `matmul_hankel`, `matmul_convolution_matrix` and
`convolution_matrix_rows` are SciFort extensions. Convolution supports `full`,
`same` and `valid`; a thin project bridge calls the native geometry function.

## Buffer and error contracts

Raw generated calls expose reviewed lengths and output extents explicitly.
Arrays use column-major storage; complex arrays use interleaved real/imaginary
binary64 components. C callers supply valid, sufficiently large, nonoverlapping
buffers even when optional presence flags indicate absence, as specified in
each generated header. No Fortran descriptor or allocatable result crosses C.
The Python layer converts strided and endian-swapped inputs and separates
read-only arrays whose memory bounds may overlap, including disjoint strided
views. Returned arrays own their output storage.

Raw calls return integer status codes. Python convenience methods raise
`LinAlgError` for nonzero native status and reject detectable type, shape and
option errors before execution. Raw output behavior on numerical failure follows
the per-entry native contract; direct integer Fiedler buffers are zeroed on
overflow, while staged complex outputs are published only on success.
Native shape documentation records the matching
dimensions, optional relationships, empty extents and capacity constraints.

## Validation scope

The consuming tests cover all 86 raw typed methods against saved SciPy values,
native/C agreement, strict C11/C++11 clients, native regression programs,
mixed complex values, leading batches, axis changes, optional arguments,
integer boundaries, invalid inputs and output ownership. Checked and optimized
builds exercise the same interfaces. The remaining structured-matrix work
includes Khatri-Rao overloads and block-diagonal construction; their interfaces
are not claimed by this batch.

Local validation passed all 14 consuming tests in each profile, compiling a
107-source dependency closure rather than unrelated native modules. Saved
reference values use SciPy 1.15.3. Existing 356 individual C headers, 4,490
generated Python signatures and all 1,044 previous production-source dependencies
and compiler options are preserved; the production build plan adds 93 sources.
After the conservative strided-input alias fix, all five affected convenience
tests passed again in each profile; the numerical adapters were unchanged.
The full generator suite passed all 244 tests, and the final freshness check
verified 1,991 artifacts. Both 107-source compiled fingerprints match final files.

Focused CMD commands:

```text
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_structured_matrices_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_structured_matrices_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

The checked profile uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`; the optimized
profile uses `-O3`. Both add `-std=f2018 -fimplicit-none
-Werror=implicit-interface`. C11/C++11 clients use `-Wall -Wextra -Werror`.
The local compiler is GNU Fortran 17.0.0 20261129 (experimental) on Windows;
these checks do not establish validation on other platforms. Generator changes
also require the full generator suite and pipeline freshness check described
in [the generator guide](../tools/cabi_generator/README.md). A final full
`fpm test` remains required before merge or release.
