# Dense interpolative decomposition and SVD interfaces

Ten reviewed configurations generate 24 real/complex methods: fixed and adaptive
column interpolative decompositions, skeleton/interpolation/reconstruction helpers,
ID-to-SVD conversion, deterministic interpolative SVD and randomized ID/SVD.
The generator emits explicit-shape Fortran adapters, C headers and typed Python
calls. Small SciFort bridges copy tolerance-selected native allocations into
caller-capacity buffers. All decomposition, sketching, fitting and rank selection
remain in the existing native algorithms.

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.array([[1., 0., 1.], [0., 1., 1.], [1., 1., 2.]])
idx, proj = api.linalg.interp_decomp(a, 2, rand=False)
b = api.linalg.reconstruct_skel_matrix(a, 2, idx)
approximation = api.linalg.reconstruct_matrix_from_id(b, idx, proj)
u, s, v = api.linalg.id_to_svd(b, idx, proj)
k, idx, proj = api.linalg.interp_decomp(a, 1e-10, seed=17)
u, s, v = api.linalg.interpolative_svd(a, 1e-10, seed=17)
# The reconstruction is (u * s) @ v.conj().T.
```

## Decomposition and reconstruction

`interp_decomp(a,eps_or_k,rand=True,seed=None,oversampling=None)` accepts A `(m,n)`
with nonnegative matrix extents. An integer target requests a fixed rank
`0<=k<=min(m,n)` and returns `(idx,proj)`. A floating target requests a finite
relative Frobenius tolerance `0<=eps<1` and returns `(k,idx,proj)`. Boolean targets
are rejected. Indices form a zero-based permutation of n columns in Python;
raw C/Fortran indices remain one-based. Coefficients have shape `(k,n-k)`.

The first k permuted columns form B `(m,k)` and
`A[:,idx[k:]]` is approximated by `B@proj`. Native public helpers are available
through the convenience methods:

- `reconstruct_skel_matrix(a,k,idx)` selects B.
- `reconstruct_interp_matrix(idx,proj)` returns P `(k,n)` in original column order.
- `reconstruct_matrix_from_id(b,idx,proj)` returns B@P `(m,n)`.
- `id_to_svd(b,idx,proj)` returns `(U,s,V)` for the interpolative approximation.

`id_to_svd` requires k<=min(m,n), while reconstruction from supplied factors
permits k<=n. Permutations must contain each valid index once. Corresponding
matrix extents must agree. The native methods retain their finite-input checks
and status behavior. The facade separates overlapping read-only factor buffers
before invoking the generated calls.

`interpolative_svd(a,eps_or_k,rand=True,seed=None,oversampling=None)` returns
U `(m,k)`, s `(k)` and V `(n,k)`. V contains right singular vectors, rather than
an already transposed or conjugate-transposed factor. Reconstruct with
`(U*s)@V.conj().T`. Singular values are descending and nonnegative. Fixed targets
retain the requested rank, including zero singular values; tolerance targets
select rank natively. ID-to-SVD conversion uses the skeleton and a small core
without reconstructing the full original matrix first.

Empty matrix extents, zero rank, zero matrices and full requested rank are
supported under the native contracts. Outputs retain the appropriate empty
shapes. These dense methods have no implicit leading batch axis.

## Tolerance and randomness conventions

Native deterministic rank selection uses a scaled QR-tail Frobenius criterion.
Randomized dense methods fit weights on the original scaled matrix and check a
relative Frobenius residual, growing the sketch when required. These native
Frobenius stopping rules differ from SciPy's spectral-norm targets. Valid pivot
choices, phases, ranks near numerical thresholds and random streams can differ
between backends. No wrapper substitutes SciPy calculations for native work.

`rand=False` selects the deterministic algorithm. Native randomized methods use
call-local Park-Miller/Box-Muller state. The optional signed int64 `seed` and
nonnegative integer `oversampling` are SciFort extension options. None preserves
native absence: the current native seed is 20261110 and extra sketch rows default
to 8. Explicit seeds reproduce the same native stream on repeated calls with
the same inputs and toolchain. Calls consume no hidden module RNG state and do
not advance a supplied Python RNG object. Supplying these options with rand=False
raises ValueError.

All signed int64 seed values are supported, including the most-negative value.
The separately recorded seed-normalization correction preserves canonical
nonnegative residues without the checked-build abort previously observed at
that boundary. Oversampling is capped by the native sketch geometry before
arithmetic that could overflow; its maximum C-int value is covered by tests.

The reviewed dense call chains and generated adapters explicitly permit
recursion and use local state, enabling independent concurrent callers in debug
builds. The concurrency regression covers real/complex fixed/tolerance targets
and deterministic/randomized calls.

## Caller-capacity adaptive results

The adaptive raw groups call the native tolerance routine once, then copy its
result into bounded buffers. ID uses `idx(n)` and `proj(cap,n)`: only the leading
`(k,n-k)` coefficient block is populated. SVD uses U `(m,cap)`, s `(cap)` and
V `(n,cap)`. On success all spare capacity is zero.

Capacity must be at least the selected k. Insufficient capacity after a
successful native calculation returns status 9 while retaining required k;
bridge result buffers remain zero. Complex C arrays follow the generated staged
publication rule below and retain their caller values on failure. Native failure
preserves the native status and gives k=0. Adapter validation failures occur
before bridge execution and preserve caller storage.

The Python convenience layer supplies cap=min(m,n), avoiding a repeated native
calculation to discover rank, and returns independent compact copies of the
leading results. This can allocate more transport storage than the exact native
rank-dependent arrays. A raw cap=0 call can discover a nonzero required rank;
a subsequent larger-capacity call recomputes the native decomposition.

The fixed-rank ID methods use the generator's existing allocatable-output
support. Raw callers provide `rank_extent=k` and `tail=n-k`; both native
allocations are checked before publication. A mismatched requested tail returns
status 9 without changing result buffers. Python derives the ordinary geometry.

## C buffers and status

Arrays use contiguous column-major storage; complex elements use interleaved
real/imaginary doubles. Matrix dimensions are C ints, seeds use int64_t, and
optional scalar presence flags are 0 absent or 1 present. Every pointer must be
valid and non-NULL, including empty-array buffers and scalar output/status
slots. Buffers must not overlap. No Fortran descriptors or logical/character
representations cross C. Strided and endian-swapped Python inputs are converted.

Invalid generated dimensions, flags, result geometry or insufficient capacity
return status 9. Other statuses retain native meaning. Fixed ID allocated
results publish only on success and matching extents. Direct real/integer output
buffers otherwise follow native/bridge assignment and failure behavior; complex
array results are staged and published only on success. Raw calls expose status;
convenience calls raise LinAlgError on native failures and reject detectable
invalid types, index ranges and fixed ranks before execution.

See the [fixed ID](id_fixed_complex_shapes.md),
[randomized ID](id_random_complex_shapes.md),
[interpolative SVD](id_svd_complex_shapes.md) and
[adaptive capacity](id_adaptive_complex_shapes.md) contracts for exact entries.

## Validation

Focused CMD commands:

```text
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_interpolative_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_interpolative_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

GNU Fortran 17.0.0 20261129 (experimental), Windows, was used locally.
Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags use
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Strict C11/C++11 clients use `-Wall -Wextra -Werror`. References use NumPy 2.2.6
and SciPy 1.15.3 on Python 3.13.3, without importing implementation source.

All 11 consuming tests pass in both profiles. They cover all 24 generated calls,
exact native/C agreement, strict C/C++ clients, reconstruction and orthogonality,
Frobenius errors, empty/rank boundaries, capacities, invalid inputs, explicit and
absent seed/default options, int64 seed extrema, maximum oversampling and
independent concurrent calls. Seven native regression programs include the
unchanged dense/operator suites and the seed-boundary regression. The two
operator provider modules are compiled separately for those dependent native
programs. The shared-library closure has 29 sources and matching final
source/dependency fingerprints in both profiles.

After the separately committed seed correction, numerical executable statements,
imports and argument declarations remain unchanged in the four reviewed dense
providers. Purpose/shape comments and recursive attributes are added. Generator
implementation/tests are unchanged from the successful 248-test snapshot.
Full `fpm test` remains required on the final state before merge/release.

Freshness checks verified 2,483 artifacts. Compatibility review preserved 544
existing individual C headers, 4,738 generated Python signatures, all 104 linalg
facade method bodies/signatures and 1,262 production dependency/option records.
All 1,277 source hashes in the final production plan match current files.
