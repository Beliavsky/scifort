# Factor application and conversion interfaces

Twenty-four reviewed manifests generate 30 methods: eight mixed real/complex
QR products, four compact QR applications, four cosine-sine decompositions,
six eigenbasis conversions and eight typed rectangular diagonal constructors.
Explicit-shape Fortran adapters, C headers and low-level Python calls are
emitted by the generator. The project Python facade chooses types and result
geometry; all numerical operations execute in existing native Fortran routines.

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
a = np.arange(6., dtype=float).reshape(3, 2)
q, r = api.linalg.qr_multiply(a, np.eye(2), mode="left")
factors = api.linalg.qr_factor(a)
product = api.linalg.qr_apply(factors.af, factors.tau, np.ones(2), mode="left")
u, cs, vh = api.linalg.cossin(np.eye(4), p=2, q=2)
sigma = api.linalg.diagsvd(s=np.array([1, 2], dtype=np.int64), M=3, N=2)
```

## Compact QR application and products

With A or compact AF of shape `(m,n)`, `m,n>=1`, put `k=min(m,n)`.
`qr_multiply(a,c,mode="right",pivoting=False,conjugate=False)` returns
`(product,R)` or `(product,R,pivots)`, with R `(k,n)` and Python zero-based
pivots satisfying `Q@R=A[:,pivots]`. Raw C/Fortran permutations remain one-based.
Requesting pivots enables native pivoting rather than merely requesting a buffer.

For left multiplication C is `(k,p)` and the result is `(m,p)`; vectors of
length k produce vectors of length m. For right multiplication C is `(p,m)`
and the result is `(p,k)`; vectors of length m produce vectors of length k.
Zero independent p extents are permitted. `conjugate=True` applies elementwise
conjugation of Q. It does not transpose Q or change these shapes.

`qr_apply(af,tau,c,mode="right",conjugate=False)` is a SciFort extension
reusing matching compact Householder factors, with tau `(k)`. It avoids forming
Q explicitly. Obtain AF/tau from `qr_factor`; its existing result also contains
an optional pivot permutation. `qr_unpack` returns `(Q,R)`.

Real/complex A and C have separate generated product routes. Mixed routes use
the native complex factorization where required; their factor phases can differ
from a real-only factorization. `qr_apply` promotes AF, tau and C together when
any input is complex. Nonfinite inputs are rejected by the native backend.

## Cosine-sine decomposition

`cossin(x,p=None,q=None,separate=False,swap_sign=False,compute_u=True,compute_vh=True)`
requires a real orthogonal or complex unitary square X of order m>=2, with
`1<=p,q<m`. Omitted partitions use `m//2`. Full output satisfies `U@CS@Vh=X`;
CS is real even for complex X. Native checks reject nonunitary inputs.

`separate=True` returns `((u1,u2),theta,(v1h,v2h))`, using transpose factors
for real input. Block orders are p, m-p and q, m-q, with
`len(theta)=min(p,m-p,q,m-q)`. `swap_sign` selects the native middle-factor
sign convention. Disabling a factor returns empty `(0,0)` arrays (a pair of
empty blocks in separate mode). These flags control publication; the current
native implementation still computes the complete factors internally.

## Real eigenbasis conversion

`cdf2rdf(w,v)` returns real `(wr,vr)` with `A@vr=vr@wr` for a valid eigenbasis.
W is `(n)` and V is `(n,n)`, or both have a matching positive leading batch
extent. Empty order n=0 is permitted. Generated routes cover complex W/V,
real W/V and real W with complex V; complex W promotes V to complex.

Native conjugate pairs are matched in occurrence order under native tolerances;
real roots may intervene, while interleaved nonreal pairs are rejected. The
first member's eigenvector supplies the real basis columns; arbitrary phase
choices for the second member are not independently incorporated. With real
roots, complex V is projected onto its real part. Callers must supply an
appropriate nonsingular eigenbasis; conversion does not solve an eigenproblem.

## Typed rectangular diagonal construction

`diagsvd(s,M,N)` preserves these existing positional and keyword names. S has
shape `(min(M,N))` or `(batch,min(M,N))`, with M,N>=0 and positive batch extent.
Outputs are `(M,N)` or `(batch,M,N)` with copied diagonal entries and zeros
elsewhere. All permitted empty matrix extents are retained.

Generated channels preserve int32/int64 exactly, including int64 values above
2**53, and support binary64 real/complex values. Boolean inputs become int32;
unsigned values use the checked int64 conversion and reject out-of-range values.
The diagonal entries need not be nonnegative singular values. Raw typed native
methods copy nonfinite values. The established convenience API still rejects
nonfinite real vectors; batch/complex calls follow their typed native methods.
Existing facade objects without the new groups retain their original SVD route.

## C buffers and verification

Arrays use contiguous column-major storage; the leading batch index varies
fastest. Complex elements use interleaved real/imaginary doubles. All buffers
must be valid, non-NULL and nonoverlapping, including empty-array pointers.
Callers supply output dimensions consistently with the individual contracts:
[QR](qr_map_cc_matrix_shapes.md), [cosine-sine](cs_decomp_complex_shapes.md),
[eigenbasis](eig_real_basis_complex_batch_shapes.md) and
[diagonal construction](svd_diagonal_i64_batch_shapes.md).

Reviewed boolean/enum/presence values are C integers. Invalid generated extents
or flags return status 9 before native execution; other statuses retain native
meaning. Real/integer outputs follow native assignment and failure behavior;
complex array outputs are staged and published only on success. Scalar output
and status pointers must also remain valid. No compiler descriptors or Fortran
logical/character representations cross the ABI. Python handles strided and
endian-swapped arrays, separates overlapping inputs and allocates independent
outputs. Raw calls expose statuses; facade calls raise on native failure.

Focused CMD commands:

```text
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_factor_maps_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_factor_maps_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds
use `-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Strict C11/C++11 clients use `-Wall -Wextra -Werror`. The local compiler is
GNU Fortran 17.0.0 20261129 (experimental), Windows.

The focused suite covers all 30 native/C methods, strict C/C++ clients,
mathematical reconstruction, mixed types, native compact-factor reuse, exact
int64 values, legacy diagonal dispatch, original regression programs and the
native eigensolver integration. Native executable statements are unchanged;
the four providers receive purpose and assumed-shape documentation. Generator
implementation/tests are unchanged from the verified 246-test run. A full
`fpm test` remains required on the final code state before merge/release.

All 11 consuming tests passed in each profile. The focused build closure has
47 sources, and compiled source/dependency fingerprints match the final files.
Freshness checks verified 2,387 pipeline artifacts. Compatibility review preserved
506 existing individual C headers, 4,674 generated Python signatures and all
1,218 existing production source/dependency/option records. All 104 existing
linalg convenience signatures remain unchanged; only the diagonal dispatch body
is intentionally extended.
