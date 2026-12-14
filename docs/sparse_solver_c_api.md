# Sparse solver C and Python interfaces

The sparse solver adapters are generated from reviewed native signatures and
consumer policies in `bindings/cabi_config/forwarding/sparse_*.json`. They retain
the native algorithms, parameter defaults and stopping criteria. The generator
remains project-independent; solver names, numerical completion policies and
NumPy conventions are configured by SciFort.

| Generated group | Entries | Scope |
| --- | ---: | --- |
| `sparse_iterative` | 12 | Eight solvers and four explicit ILU variants |
| `sparse_least_squares` | 2 | LSMR and LSQR with native stopping summaries |
| `sparse_spectral` | 9 | Eigen/SVD methods and four LOBPCG operator combinations |
| `sparse_direct` | 8 | CSR/CSC, vector/block and general/triangular solves |
| `sparse_factors` | 12 | LU/ILU construction, validity and factor solves |
| `sparse_matrix_functions` | 4 | CSR/CSC powers and inverses |
| `sparse_norms` | 14 | Norm orders, axis norms, bandwidth and triangular structure |

The shared `sparse_ownership` group also adds four LU/ILU create/destroy entries.

## Python use

After loading a built library through `Scifort`, use `api.sparse.linalg` with
SciFort sparse matrix owners:

```python
import numpy as np

matrix = np.array([[4., 1.], [1., 3.]])
b = np.array([1., 2.])
with api.sparse.from_dense(matrix) as a:
    result = api.sparse.linalg.cg(a, b, rtol=1e-12)
    assert result.info == 0
    np.testing.assert_allclose(result.x, np.linalg.solve(matrix, b))
    with api.sparse.linalg.factorize(a) as factor:
        direct = factor.solve(b)
        np.testing.assert_allclose(direct.x, result.x)
```

`SparseSolveResult.x` is a copied solution or last usable iterate. Its `info`
retains the exact native numerical completion code. `diagnostics` contains the
native iteration, residual or least-squares summaries supplied by that method.
`SparseEigenResult` and `SparseSVDResult` similarly retain spectral diagnostics.
Approximate results with a positive native completion code are returned so the
caller can decide whether to use them. Negative native failures and call-level
transport errors raise `ValueError` in the convenience layer.

`iterative` and the named `cg`, `bicg`, `cgs`, `qmr`, `tfqmr`, `bicgstab`, `gmres`
and `minres` methods preserve their native optional tolerances, initial guesses,
iteration limits and preconditioner options. An ILU factor can be passed to
`cgs`, `tfqmr`, `bicgstab` or `gmres` through `ilu=`. `factorize(method=...)`
selects `splu`, `spilu` or `ilu0`; `spilu` follows SciFort's documented
implementation rather than promising SuperLU algorithm parity.

Direct solves accept a vector or a matrix of right-hand sides. `spsolve` supports
real CSR and CSC owners; `triangular=True` selects native triangular solves.
Factors own their storage independently of their source matrix. Close them or
use a context manager. Implicit copies and pickling are rejected. Output arrays
are independent copies and remain usable after the factor is closed.

`lsmr` and `lsqr` accept rectangular real CSR operators. Their numerical `info`
values are native stopping codes, not a shared boolean success convention.
`lsqr(calc_var=True)` returns its variance estimate in `diagnostics['var']`.
`eigen` selects `eigsh`, `eigsh_lanczos`, `eigs` or `eigs_arnoldi`. `svds` returns
left vectors, ascending singular values and transposed right vectors. `lobpcg`
supports optional generalized and preconditioner operators plus constraints.
`norm`, `inv` and `matrix_power` retain native CSR/CSC overloads.
Python norm axes are 0/1; raw generated and C calls retain native axes 1/2.

The raw generated Python groups are also available on `api`, with explicit
output capacities and `ArrayResult` transport statuses. They use C/native
conventions and do not replace native errors with Python convenience exceptions.

## C contracts

Include the generated `include/scifort_generated_sparse_*.h` header for each
group, or the aggregate generated header after pipeline regeneration. Each
prototype and shape page records explicit extents and optional-presence flags.
Arrays are contiguous column-major storage. Buffers and scalar output pointers
must be valid, including zero-size array buffers. Distinct input/output buffers
must not overlap. A live opaque owner must have the exact reviewed type.

LU and ILU constructors use fresh staging values. Native status and validity
checks must pass before replacing the caller's existing factor. A failed
construction preserves the old factor. No descriptor, module file, allocator
or compiler-dependent symbol naming crosses C. Release owners exactly once with
their generated destructor. The generator rejects aliased distinct owner slots.

The call-level integer output is named `info` in most solver groups and `istop`
in the least-squares group. Zero means the transport completed and results may
be read. A separate `native_info` output retains the numerical code. Reviewed
iterative, least-squares and spectral entries map nonnegative native codes to
call-level zero; direct solves and factors accept only native zero. Native
negative codes remain errors. Transport allocation failure is 8; invalid
handles, flags, dimensions or insufficient output capacity return 9.
Rejected constructed-factor or sparse-result representations return 1 before
replacing the destination.

Allocated output capacities report their required extents through `used_*`
outputs. A successful native solve followed by a capacity failure still has
call-level status 9; its ordinary numerical outputs must not be used. A caller
can size buffers from the documented matrix dimensions or retry with reported
extents. Convenience methods allocate known sizes before solving and do not run
the numerical method twice for a size query.

Independent owners can be used concurrently. Generated Python handles lock
their call lifetimes; closing a handle concurrently through an unrelated raw C
alias remains outside the ownership contract. No global mutable solver state is
introduced.

## Coverage still to add

This batch covers real sparse systems. The subsequent
[persistent-basis interfaces](sparse_recycling_c_api.md) expose LGMRES/GCROT
recycle arrays through caller-owned states. Complex sparse solvers and operator
callback entry points remain separate interface work. Matrix-exponential/Krylov action routines and copied nested factor
fields also remain to be exposed. These gaps do not reduce the project-wide
objective of covering every public native procedure.

## Validation

The native contract and recursion edits passed the following 24 programs in both
checked and optimized builds with GNU Fortran 16.2.0 (MinGW-UCRT r3) and GNU
Fortran 17.0.0 20261129 experimental:

```text
test_sparse_arnoldi             test_sparse_arnoldi_block
test_sparse_arnoldi_schur       test_sparse_bicg_cgs
test_sparse_direct             test_sparse_eigs
test_sparse_eigs_shift         test_sparse_eigsh
test_sparse_lanczos            test_sparse_lanczos_locked
test_sparse_linalg             test_sparse_lobpcg
test_sparse_lsqr_ilu0           test_sparse_minres
test_sparse_qmr_tfqmr           test_sparse_recycling
test_sparse_restarted_shift    test_sparse_spilu
test_sparse_svds               test_sparse_formats_norm
test_sparse_matrix_functions   test_sparse_onenorm_expm
test_sparse_expm_multiply      test_sparse_funm_krylov
```

These runs used `-std=f2018 -fimplicit-none -Werror=implicit-interface`, with
`-O0 -g -fcheck=all -fbacktrace -ftrapv` or `-O3`. The numerical AST comparison
also verified unchanged native statements/declarations after removing the new
recursion qualifiers. Native tests alone do not establish C/Python coverage;
the foreign-interface tests are in
[`test_sparse_solver_c_api.py`](../bindings/python/tests/test_sparse_solver_c_api.py).

The foreign-interface tests passed with both compiler versions in checked and
optimized modes, including strict C11/C++11 clients. Final additions also passed
focused checked runs. All eleven tests passed using the published generated
Python module and its development build plan with GNU Fortran 16.2.0:

```bat
set "PATH=C:\gcc16\mingw64\bin;%PATH%"
set "FC=C:\gcc16\mingw64\bin\gfortran.exe"
set "PYTHONPATH=%CD%\bindings\python;%CD%\bindings\python\tests"
python -m unittest test_sparse_solver_c_api -v
```

Setting `SCIFORT_QUADRATURE_CHECKED=0` selects the fixture's `-O3` build; its
default is the checked flag set above. Separate build labels isolate the two
compilers' objects. Documentation examples are executed by the test suite.

The complete regeneration produced 3,351 artifacts. The read-only pipeline
check passed with zero cache misses or parser calls. Compatibility review
preserved all 730 previous generated class/method sets and every pre-existing
C declaration. The additional owner factories extend their existing group.
