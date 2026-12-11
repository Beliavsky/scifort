# LDL/RQ factorizations and QR edits

Ten reviewed manifests generate 20 real/complex adapters: two LDL factorizations,
four RQ methods, four R-only RQ methods, four QR updates, four QR insertion methods
and two QR deletion methods. The generator emits explicit-shape Fortran wrappers,
C headers and typed Python calls. The convenience layer selects types, converts
indices and computes result geometry; native Fortran performs all factorization
and update arithmetic.

```python
import numpy as np
from scifort import Scifort

api = Scifort(library_path)
lu, d, permutation = api.linalg.ldl(np.array([[0., 1.], [1., 0.]]))
r, q = api.linalg.rq(np.arange(6.).reshape(2, 3), mode="economic")
q, r = api.linalg.qr(np.eye(3))
q, r = api.linalg.qr_update(q, r, np.array([.1, .2, .3]), np.ones(3))
q, r = api.linalg.qr_insert(q, r, np.ones(3), 0, which="col")
q, r = api.linalg.qr_delete(q, r, 0, which="col")
```

All methods use binary64 real/complex arrays. Strided and endian-swapped inputs
are converted, and potentially overlapping read-only buffers are separated.
Outputs have independent storage. Raw calls return statuses; convenience methods
raise `LinAlgError` for native failures and reject detectable type/shape/option
errors before execution. Overwrite options and alternative precision kinds are
not exposed.

## LDL

`ldl(a,lower=True,hermitian=True)` accepts a square matrix, including order zero.
It returns `(lu,d,permutation)` with `A=LU D LU^H` for Hermitian input or
`A=LU D LU^T` for symmetric input. D has diagonal blocks of order one or two;
singular matrices can still be factorable. LU need not be triangular until its
rows are indexed by the returned permutation. Python indices are zero-based;
raw C/Fortran permutations remain one-based. Different valid pivot choices can
produce different factors from SciPy.

Only the selected triangle is authoritative, including its finite-value checks.
An unused opposite triangle may contain NaNs. Hermitian complex input must have
an exactly real diagonal: SciFort rejects nonzero imaginary diagonal entries
instead of discarding them. For real input `hermitian` does not alter arithmetic.
There is no implicit LDL batch axis or `check_finite=False` bypass.

## RQ

`rq(a,mode="full",check_finite=True)` accepts `(m,n)` or a leading native batch
`(batch,m,n)`. Matrix dimensions can be zero; explicit batches must be positive.
With `k=min(m,n)`, full mode returns R `(m,n)` and Q `(n,n)`, while economic mode
returns R `(m,k)` and Q `(k,n)`. Batch results retain the leading extent.
Q has orthonormal/unitary rows, so `R@Q=A`. Factor signs/phases may differ from
SciPy's backend.

Mode `"r"` selects the native R-only implementation, returning an R array with
the original input shape and avoiding construction of Q. The raw RQ methods
expose `nq`, the Q row count/R column count; callers must select it consistently
with the full/economic mode. Empty matrix results retain the native full-mode
identity Q convention. Disabling the optional front-end finite check does not
make nonfinite values valid: the underlying QR backend still rejects them.

## QR update, insertion and deletion

Inputs are Q `(m,h)` and R `(h,n)`, with `m,n>=1` and `h=m` or `min(m,n)`.
Callers supply orthonormal/unitary Q and its matching upper trapezoidal R.
Native shape validation does not independently prove orthogonality.

`qr_update(q,r,u,v)` accepts two vectors of lengths m/n or two matrices
`(m,rank)`/`(n,rank)`. It factors `Q R + U V^T` for real arrays or
`Q R + U V^H` for complex arrays. A zero-column update copies Q/R after finite
validation. Mixed real/complex Python inputs select the complex native method.

`qr_insert(q,r,u,k,which="row")` inserts at zero-based k, including either end.
A vector inserts one row or column. Matrix U is `(count,n)` for rows or
`(m,count)` for columns; count zero is a valid no-op. Row insertion changes m;
column insertion changes n. Dependent column insertions retain the native
refactorization fallback rather than promising independent new directions.

`qr_delete(q,r,k,p=1,which="row")` removes p consecutive rows or columns, with
zero-based k. Passing `p=None` preserves actual Fortran absence and its default
count one. The start/count must fit the selected axis; deleting an entire axis
is supported. Native range checks reject large C/default-integer values without
overflowing `start+count-1`.

For insert/delete, let `(mnew,nnew)` be the edited matrix shape. The new Q column
count is `mnew` when the incoming `h=m`; otherwise it is `min(mnew,nnew)`.
This is the native full/thin convention, including square or wide input factors
whose Q is square. Qnew is `(mnew,hnew)` and Rnew is `(hnew,nnew)`. Raw methods
expose these extents explicitly. C/Fortran edit positions are one-based; Python
converts them. QR edit methods have no implicit batch axis, and always enforce
their native finite-input checks.

## C contracts and validation

Generated arrays use contiguous column-major storage, with pairs of doubles for
complex components. For native batch arrays the leading batch index varies
fastest in Fortran storage order. Every array pointer must remain valid and
non-NULL, including for empty arrays; scalar output/status slots must be valid.
Buffers must not overlap. No native descriptors, logical representation or
compiler-dependent character data crosses C. Boolean options use reviewed C int
values; mode/direction enums are documented in each generated header. The
optional deletion count uses a presence flag and a scalar value.

Generated extent/flag errors return status 9 before native execution. Other
statuses retain native meaning. Direct real/integer output buffers follow native
zero-on-failure behavior; complex output arrays are staged and published only on
success. An LDL permutation can be zeroed on failure even when complex factor
buffers remain unchanged. See the individual
[LDL](ldl_complex_shapes.md), [RQ](rq_complex_batch_shapes.md) and
[QR edit](qr_edit_complex_vector_shapes.md) contracts for precise dimensions.

Focused CMD commands:

```text
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_factor_edits_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_factor_edits_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

Checked builds use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Strict C11/C++11 clients use `-Wall -Wextra -Werror`. The local compiler is
GNU Fortran 17.0.0 20261129 (experimental) on Windows. Original native tests and
the safe deletion-range regression are included in the focused consuming suite.
The generator implementation/tests are unchanged from the previously verified
246-test run. Full `fpm test` remains required on the final code state before
merge/release; documentation-only edits do not require a numerical rerun.

All 11 consuming tests passed in each profile, including exact native/C
comparisons for all 20 adapters, strict C/C++ clients and original native
regression programs. The focused closure contains 27 sources; both compiled
source/dependency fingerprints match final files. Freshness checks verified
2,291 artifacts. Static review preserved all 496 existing individual C headers,
4,654 generated Python signatures and 1,205 production dependency/option records.
