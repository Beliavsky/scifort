# Structural inspection, band reduction and indefinite solves

Fourteen reviewed manifests generate 34 methods: 24 structural inspection
methods covering int32, int64, real and complex matrices and batches; eight
real/complex vector/matrix indefinite-system solves; and two packed-band
reductions. The generator emits explicit-shape Fortran adapters, C headers and
low-level Python bindings. Project convenience methods select types, geometry
and index conventions. Existing native procedures perform all numerical work.

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[0., 2.], [2., 0.]])
lower, upper = api.linalg.bandwidth(a)
assert api.linalg.issymmetric(a)
x = api.linalg.solve_indefinite(a, np.array([1., 2.]))
lu, d, permutation = api.linalg.ldl(a)
x_again = api.linalg.ldl_solve(lu, d, permutation, np.array([1., 2.]))
ab = np.array([[2., 3.], [1., np.nan]])  # lower packed; final slot unused
tridiag_d, tridiag_e, q = api.linalg.band_to_tridiagonal(ab, lower=True, compute_q=True)
```

## Structural inspection

`bandwidth(a)`, `issymmetric(a,atol=None,rtol=None)` and
`ishermitian(a,atol=None,rtol=None)` accept rank-two matrices or one leading
batch axis. Explicit batches must be positive; matrix extents may be zero.
Symmetry predicates require square matrices. Scalar results are Python bools;
batch predicates return NumPy boolean vectors. Bandwidth returns a pair of
integers or batch vectors. Integer inputs retain their native width and exact
comparisons, including int64 values above 2**53. Boolean input uses int32;
unsigned values use checked int64 transport and reject out-of-range values.

Optional tolerances preserve native absence. Supplied tolerances must be finite
and nonnegative; integer symmetry comparisons remain exact even with nonzero
tolerances. Real/complex approximate comparisons use the native scaled comparison
and check both directions. Hermitian complex comparisons conjugate the opposite
triangle and check the diagonal against its conjugate.

These routines expose the native compatibility conventions, including empty
matrix symmetry, zero bandwidth for any singleton dimension and the rectangular
bandwidth last-row/last-column exclusions documented in the native source.
For example, a zero `(3,5)` or `(5,3)` matrix with only its bottom-right
entry set has native bandwidth `(0,0)` under these exclusions. Exact transpose symmetry ignores diagonal NaNs; nonzero
tolerances cause diagonal NaNs to fail. Off-diagonal NaNs fail comparisons.
No blanket finite-input filter changes these rules in the Python facade.

Reviewed pure structural inspection adapters opt into the existing recursive
adapter policy so independent C/Python calls can overlap in checked builds.
All 33 native pure inspection procedures also declare recursion explicitly;
this removes compiler recursion guards without changing numerical statements.

Logical results cross C as configured integer elements (0 false, 1 true),
never as native Fortran logicals or C/C++ bools. Batched calls use the reusable
generator logical-array transport. Caller-provided Python `out` buffers have
int32 dtype and hold these encoded values; returned arrays are decoded booleans.
Required logical outputs publish native failure metadata: invalid native
tolerances, for example, define false results alongside a nonzero status.
Adapter validation failures preserve outputs before native execution.

## Packed-band reduction

`band_to_tridiagonal(ab,lower=False,compute_q=False)` is a SciFort extension.
AB has shape `(ld,n)`, ld>=1 and n>=0, using upper or lower packed storage.
For lower packing, `ab[k,j]=A[j+k,j]`; upper packing uses
`ab[ld-1-k,j+k]=A[j,j+k]`. Entries outside the active band are ignored, including
NaNs in unused slots. The effective bandwidth is `min(ld-1,max(0,n-1))`.

The method returns real `(d,e)`, with lengths n and `max(0,n-1)` and nonnegative
E on success. With `compute_q=True` it returns `(d,e,Q)`, with real orthogonal
or complex unitary Q `(n,n)`, satisfying `A=Q@T@Q.conj().T` for the real symmetric
tridiagonal T. Native complex reduction projects diagonal entries onto their
real parts before checking finiteness; callers should supply Hermitian data.
Empty order is permitted. No transformation matrix is allocated natively when
Q is absent. Raw callers select Q presence explicitly and supply the matching
E length. This differs from flags that only suppress publication after computation.

## Indefinite systems and LDL reuse

`solve_indefinite(a,b,lower=True,hermitian=True)` is a SciFort extension for
symmetric/Hermitian systems. It accepts A `(n,n)` and B `(n)` or `(n,nrhs)`;
outputs match B. Empty order and zero RHS columns are permitted. Complex input
with `hermitian=False` uses transpose symmetry. For real input the Hermitian
option does not change arithmetic. The selected triangle of A is authoritative;
unused opposite-triangle values may be nonfinite. Native factorization validates
the selected data, and singular or invalid systems return native failure status.

`ldl_solve(lu,d,perm,b,lower=True,hermitian=True)` is a SciFort extension reusing
LDL factors. LU and D are `(n,n)`, perm is `(n)`, and B/output shapes follow the
same RHS rules. Python perm is zero-based, matching `ldl`; raw C/Fortran
permutations are one-based. Each index must appear exactly once. LU indexed by
perm is unit triangular in the selected direction. D contains disjoint 1x1/2x2
diagonal blocks, including valid zero-diagonal coupled pivots. Factors must use
the same lower/Hermitian conventions as their factorization. All supplied
factor entries and RHS values must be finite. This is a factor reuse interface,
not a generic solve for arbitrary matrix triples.

Real/complex inputs are promoted together when required. No implicit leading
solve batch axis is exposed. Convenience methods raise `LinAlgError` on native
failure; generated methods retain status access and caller-buffer support.

## C contracts and validation

Arrays are contiguous column-major; a leading batch index varies fastest.
Complex elements use interleaved real/imaginary doubles. Every pointer must be
valid and non-NULL, including empty-array buffers, scalar outputs and status
slots. Buffers must not overlap. Generated logical/enum/presence values use
reviewed C integers. No compiler descriptors or noninteroperable types cross C.
Python converts strided/endian-swapped inputs, separates potentially overlapping
inputs and allocates independent outputs.

Adapter extent/flag validation returns status 9 before native execution. Other
statuses retain native meaning. Logical stage allocation/count checks are
covered by the generator contract. Direct real/integer outputs follow native
assignment/failure behavior. Complex array outputs are staged and published
only on success. Optional Q is published only on native success; absence or
failure leaves its caller buffer unchanged and returns None in Python.

See individual contracts for [inspection](matrix_inspect_i64_batch_shapes.md),
[band reduction](band_reduce_complex_shapes.md) and
[LDL solves](indefinite_complex_matrix_shapes.md).

Focused CMD commands:

```text
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_structure_solves_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_structure_solves_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds
use `-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Strict C11/C++11 clients use `-Wall -Wextra -Werror`. The local compiler is
GNU Fortran 17.0.0 20261129 (experimental), Windows. The focused suite includes
original native structure/diagonal, indefinite-solve and band-reduction programs.
Full `fpm test` remains required on the final code state before merge/release.

Eleven consuming behaviors were verified in checked and optimized profiles.
After the inspection reentrancy fix, the seven affected tests passed again,
including concurrent calls across all four types, all 34 native/C comparisons,
strict C/C++ clients and the three original native regression programs. The
unchanged band/indefinite numerical behaviors passed in the initial suite.
The 33-source focused closure has matching final source/dependency fingerprints
in both profiles. Freshness checks verified 2,443 generated artifacts.
Compatibility review preserved all 530 existing individual C headers, 4,704
generated Python signatures and 1,246 production dependency/option records.
All 104 existing linalg facade method bodies and signatures remain unchanged.
The generator implementation and tests match the successful 248-test snapshot.
