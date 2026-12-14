# Complex sparse solvers from C and Python

The generated complex solver interfaces retain native binary64 complex values,
CSR/CSC storage, solver defaults and completion codes. They cover 38 solver and
factor entries plus four LU/ILU owner lifecycle exports. Native Fortran callers
continue to use the assumed-shape procedures directly.

Python selects complex implementations from a complex SciFort matrix owner:

```python
import numpy as np

matrix = np.array([[4., 1.j], [-1.j, 3.]], dtype=complex)
rhs = np.array([1.+2.j, 3.-1.j])
with api.sparse.from_dense(matrix) as a:
    result = api.sparse.linalg.cg(a, rhs, rtol=1e-11)
    assert result.info == 0
    np.testing.assert_allclose(matrix @ result.x, rhs)
    with api.sparse.linalg.factorize(a) as factor:
        adjoint_solution = factor.solve(rhs, trans='H').x
        np.testing.assert_allclose(matrix.conj().T @ adjoint_solution, rhs)
```

`api` is a configured `scifort.Scifort` instance. These calls return
`SparseSolveResult`: `x` is a copied solution, `info` is the exact native
completion code, and `diagnostics` contains native optional outputs. A usable
last iterate with positive `info` is returned rather than discarded. Transport
failures and negative native errors raise `ValueError`.

Both CSR and CSC have CG, BiCG, BiCGSTAB, GMRES and QMR entries. All except CG
also have entries accepting an owned ILU factor. ILU construction and its
standalone vector solve use native CSR ILU(0); its solve accepts `adjoint=True`.
LU construction accepts either storage format, and LU solves accept vectors or
column-major blocks with `trans='N'`, `'T'` or `'H'`. General direct solves
accept both formats and both right-hand-side ranks. Triangular solves additionally
accept `'C'` as the native alias for conjugate transpose. Transpose/adjoint
triangular modes are a SciFort extension to SciPy's interface.

LSMR and LSQR accept rectangular CSR/CSC matrices, damping, initial iterates
and native stopping controls. LSQR can return its real variance estimates with
`calc_var=True`. Empty matrix dimensions and zero-column right-hand-side blocks
retain the native behavior. Invalid shapes and nonfinite parameters are handled
by the existing native validation and adapter contracts.

Factors own their storage independently of the source matrix. Close them or use
a context manager. Implicit copying and pickling are rejected. Failed
construction preserves a previously valid destination. Independent owners may
be used concurrently; simultaneous mutation or destruction of the same owner
requires caller synchronization.

For C, include the generated headers for
[iterative methods](../include/scifort_generated_sparse_complex_iterative.h),
[LSMR](../include/scifort_generated_sparse_complex_lsmr.h),
[LSQR](../include/scifort_generated_sparse_complex_lsqr.h),
[direct solves](../include/scifort_generated_sparse_complex_direct.h),
[triangular solves](../include/scifort_generated_sparse_complex_triangular.h),
[ILU methods](../include/scifort_generated_sparse_complex_factors.h) and
[shared ownership](../include/scifort_generated_sparse_ownership.h).
Complex buffers use interleaved pairs of doubles, real first and imaginary second;
matrix buffers are column-major. Buffer extents are explicit capacities, and
`used_*` outputs report required native extents. Status 8 means allocation
failure, and 9 means an invalid handle, invalid transport argument or insufficient
capacity. Numeric outputs are unreadable after an error except documented
required-size outputs. `native_info` is meaningful only after transport success.

All adapters are generated from consuming-project policies under
`bindings/cabi_config/forwarding/`; numerical algorithms remain in the native
providers. The generator contains no complex sparse solver special cases.

The focused integration test module compares results with NumPy/SciPy, compiles
strict C11/C++11 clients, exercises independent concurrent owners and runs the
example above. From the repository root in Windows CMD, after generating the
published bindings, select the compiler and run:

```bat
set FC=C:\gcc16\mingw64\bin\gfortran.exe
set PATH=C:\gcc16\mingw64\bin;%PATH%
set PYTHONPATH=bindings\python;bindings\python\tests
python -m unittest test_sparse_complex_solver_c_api -v
```

The fixture defaults to bounds/runtime checks. Set
`SCIFORT_QUADRATURE_CHECKED=0` to check an optimized build instead. The shared
fixture's variable name reflects its original quadrature use; it controls the
entire focused library build.
