# Lambert/Wright and rank-one through rank-fifteen reduction interfaces

One hundred and forty-two C/Python interfaces expose existing Lambert W/Wright omega routines and
real/complex softmax, log-softmax and log-sum-exp reductions. Native scalar formulas are preserved; the high-rank extension adjusts
complex array evaluation to avoid observed checked-build aborts. The reusable generator supports numeric arrays and
shape annotations through rank fifteen, validated by independent arithmetic clients.
Native reduction edits document reviewed rank-one through rank-fifteen argument
shapes and private helper contracts.

| Python group | Coverage | Interfaces |
| --- | --- | ---: |
| `lambert_values` | Single-point/array complex Lambert W, complex Wright omega, real Wright omega | 6 |
| `real_reductions` | Rank-one through rank-fifteen normalization, explicit axes and signed kept reductions | 68 |
| `complex_reductions` | Rank-one through rank-fifteen normalization, explicit axes and phased kept reductions | 68 |

The [kept-dimension and Python facade contract](reduction_keepdims_c_api.md)
describes broadcast weights, NumPy axes and scalar/kept result shapes.

See the [rank-seven through rank-fifteen contract](reduction_high_rank_c_api.md) for
the additional native kernels, shape review and validation commands.

## Lambert W and Wright omega

```python
import scifort

api = scifort.API("path/to/scifort.dll")
w = api.lambert_values.lambertw([-0.1], k=-1)
branches = api.lambert_values.lambertw_array([0.5 + 0.25j, 2. - 1j], k=1)
omega = api.lambert_values.wrightomega([3. + 4j])
real_omega = api.lambert_values.wrightomega_real_array([-5., 0., 5.])
```

Complex single-point arguments are length-one arrays; complex array methods
accept any vector length, including zero. Real inputs are promoted to complex
for Lambert W and complex Wright omega. The native real Lambert overload
performs the same promotion and returns complex values. The dedicated
`wrightomega_real(x)` method accepts a scalar real input and returns a scalar
real `value`; its array method returns a float64 vector.

All methods return `ArrayResult` with status and named `value`. Lambert array
calls use a uniform integer branch `k` and uniform real `tol`. Python defaults
are `k=0` and `tol=8*epsilon(binary64)`. Branch indices must fit C `int`;
Python rejects noninteger and out-of-range values. Native `tol` must be finite
and positive; the native minimum effective tolerance is eight times epsilon.
An invalid tolerance returns native complex NaN with valid-transport status zero.

Lambert W retains `W*exp(W)=z`, the native branch-point handling and infinity
directions. At zero the principal branch returns zero; other branches retain
the native negative-infinite real result. Wright omega retains its existing
unwinding convention, real-axis dispatch and large-real-argument iteration.
Nonfinite inputs, nonconvergence and extreme-argument accuracy limitations
remain those of the native routines. In particular, the native unwinding
helper falls back to branch zero when its winding count cannot be represented
as a default integer; this batch makes no new large-imaginary-argument accuracy
claim. No extra ABI parameter bounds or numerical algorithms are introduced.

## Reduction methods and dimensions

Both reduction groups provide the following vector/matrix raw methods. The
complex group promotes real numeric inputs to complex128. Rank-three through rank-fifteen
explicit-axis methods are described in the linked kept-dimension contract.

| Methods | Result shape | Meaning |
| --- | --- | --- |
| `logsumexp_1d`, `logsumexp_signed_1d` | `(1,)` | Reduce a whole vector |
| `logsumexp_2d_all`, `logsumexp_signed_2d_all` | `(1,)` | Reduce a whole matrix |
| `logsumexp_2d_columns`, `logsumexp_signed_2d_columns` | `(n_cols,)` | One result per column; reduce Fortran dimension 1 / NumPy axis 0 |
| `logsumexp_2d_rows`, `logsumexp_signed_2d_rows` | `(n_rows,)` | One result per row; reduce Fortran dimension 2 / NumPy axis 1 |
| `softmax_1d`, `log_softmax_1d` | Input shape | Normalize the vector |
| `softmax_2d`, `log_softmax_2d` | Input shape | Normalize according to the `axis` option below |

Raw matrix normalization uses Fortran-oriented axis values:

| Raw `axis` | Normalization | Corresponding NumPy axis |
| ---: | --- | --- |
| 0, the default | All matrix entries | `None` |
| 1 | Each column | 0 |
| 2 | Each row | 1 |

Ordinary log-sum-exp returns the named `value` array. Signed real methods return
`logabs` and `sign_value`, with signs `-1`, `0` or `1`. Signed complex methods
return real `logabs` and complex unit `sign_value` (the sum's phase). Exact zero
sums give negative-infinite `logabs` and zero sign/phase. Negative real sums
give NaN in ordinary real log-sum-exp; signed methods retain their magnitude
and sign. Ordinary complex log-sum-exp retains the native logarithm branch.

## Weights and native numerical behavior

All raw log-sum-exp methods require an array `b` with exactly the shape of `x`,
including unweighted calls. `has_b=0`, the Python default, omits native weights;
`has_b=1` applies `b`. The supplied buffer remains valid and shape-matched when
ignored. For example:

```python
import numpy as np

x = np.array([[1000., 999., 995.], [998., 997., 996.]])
b = np.array([[1., -0.5, 2.], [2., 1., -0.25]])
weighted = api.real_reductions.logsumexp_signed_2d_columns(x, b, has_b=1)
plain = api.real_reductions.logsumexp_2d_all(x, np.ones_like(x))
probabilities = api.real_reductions.softmax_2d(x, axis=2)
```

Raw adapters require full matching weights; prepare scalar or trailing-vector
weights with NumPy broadcasting before calling them. The native Fortran API
continues to support its documented joint broadcasting, including expansion of
singleton input axes. Those contracts are documented in the native source.
Python-style optional/broadcast weights, tuple/negative axes and `keepdims`
are follow-up facade work; these raw methods use the table above.

Max-shift evaluation and compensated accumulation retain the existing native
stability. Zero-weight terms are skipped before examining their logarithmic
input, so a zero weight can mask an input NaN. Unweighted calls ignore all
weight values, including NaNs. Real positive/negative accumulators and complex
real/imaginary accumulators retain their native cancellation and phase behavior.
NaNs, infinite weighted terms and normalization of nonfinite arrays retain
native numerical results; status zero does not promise finite output.

All extents may be zero. A whole empty reduction gives negative-infinite
logarithmic magnitude and zero sign/phase. Reducing the rows of a `(0,n_cols)`
matrix produces `n_cols` empty-sum results; reducing its columns produces an
empty result. Empty normalization results retain the input shape.

## Array ownership, statuses and shape documentation

Native allocated results remain inside Fortran. Generated adapters verify every
allocation's rank/extents before publishing any allocated output. This includes
both magnitude and sign/phase arrays in signed calls. Whole reductions allocate
exactly one entry; the raw Python `one` output-extent keyword defaults to one.
Requesting another positive extent gives status 3 and preserves caller buffers.

| Status | Meaning |
| ---: | --- |
| 0 | Valid call, including native numerical NaNs/infinities |
| 1 | Invalid extent, bridge shape, normalization axis or weight-presence flag |
| 3 | Native allocated output is absent or has an unexpected extent |

For these reductions, call-level errors preserve all caller-owned output
arrays. Lambert complex outputs are likewise published only on status zero.
Negative C extents are rejected before native bridge execution.

C symbol names use `scifort_complex_` for complex methods. Real Wright omega
uses `scifort_wrightomega_f64` and `scifort_wrightomega_array_f64`; reduction
names otherwise follow the raw Python method names with `_f64` appended.
Matrices are column-major. Complex storage uses interleaved doubles, real
component first, equivalent to physical Fortran shapes `(2,n)` and
`(2,n_rows,n_cols)`. Scalar complex points use `(2,one)`. No allocation,
assumed-shape descriptor or compiler-specific complex layout is exposed.

C callers provide contiguous, nonoverlapping buffers and valid non-null array
and scalar-output pointers, including empty calls. Python `out` accepts exact
shapes, writable native-endian float64 or complex128 buffers as appropriate.
Output/input overlap, wrong shapes/dtypes and read-only buffers are rejected.
Successful calls return the same supplied buffer objects. Matrix output buffers
must use the contiguous layout required by the generated runtime.

New bridge comments use reviewed structured dimension contracts. Native
rank-one/rank-two reduction comments document input and result extents, scalar
and trailing broadcast weights, empty cases, invalid-dimension results,
keepdims shapes and private helper requirements. Higher-rank native procedures
are outside this documentation batch. Explicit-shape generated declarations
omit redundant shape annotations and inherit module imports and typing rules.

- [Lambert/Wright shape contracts](lambert_values_shapes.md)
- [Real reduction shape contracts](real_reductions_shapes.md)
- [Complex reduction shape contracts](complex_reductions_shapes.md)

## Provenance and original rank-one through rank-six validation

The validation record below predates the rank-seven through rank-fifteen extension.
See its [current validation contract](reduction_high_rank_c_api.md) for the new
interfaces and dependency-closure builds.

Original MIT bridge code calls existing native routines. Lambert/Wright retains
its independent DLMF 4.13 provenance. Reduction kernels retain their existing
provenance, including the SciPy 1.17 BSD-3-Clause adaptation of the complex
log-softmax branch convention. The source notice and full license in
[THIRD_PARTY_LICENSES.md](../THIRD_PARTY_LICENSES.md) are preserved.
No new third-party implementation or dependency is added; MIT transport does
not relicense its numerical dependencies.

All seventeen focused tests pass in checked and optimized builds, with the
documented `-Og` native-caller exception below. They cover all 70 transport
paths, C11/C++11 clients, selected branches, defining residuals,
reference values, scalar/array agreement, real/complex weights, cancellation,
signs/phases, normalization, both matrix axes, empty extents, zero-weight NaN
masking, nonfinite cases, integer input checks, invalid options and atomic
allocated-output publication. Eleven existing native regressions retain their
assertions: Lambert W, complex/broadcast/expanding reductions, rank-three
reductions, real/complex/weighted rank-four reductions, ordinary/weighted
rank-five reductions and rank-six reductions. Test-only import
substitutions use the low-rank module
directly to avoid compiling unrelated high-rank facade modules.

Compiler: Equation gfortran/gcc/g++ 17.0.0 20261129 (experimental), Python 3.13.3,
NumPy 2.2.6, SciPy 1.15.3 and fparser 0.2.5. Checked flags:
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags: `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The checked native `reductions_rank5_weighted` regression caller uses `-Og`
with all checks/assertions retained; the DLL and ABI client stay at `-O0`.
The [compiler-sensitive limitation](reduction_keepdims_c_api.md#validation-and-limits)
records the reproducible `-O0` abort and the current workaround.
Exact local CMD commands:

```bat
set SCIFORT_LAMBERT_REDUCTIONS_PYTHON=%CD%\build\reductions-56-work\python\_generated.py
set SCIFORT_LAMBERT_REDUCTIONS_BASELINE=%CD%\build\python-bindings\8560a7a140252687
python -m unittest discover -s bindings/python/tests -p test_lambert_reductions_c_api.py -v
set SCIFORT_LAMBERT_REDUCTIONS_BASELINE=%CD%\build\python-bindings\a29a106d8c8cf97e
python -m unittest discover -s bindings/python/tests -p test_lambert_reductions_c_api.py -v
set SCIFORT_LAMBERT_REDUCTIONS_PYTHON=
set SCIFORT_LAMBERT_REDUCTIONS_BASELINE=
```

Focused builds recompile Lambert/Wright, the low-rank reduction module,
bridges, adapters and clients with the compiler above. Unchanged dependencies
use cached DLLs built with gfortran 17.0.0 20260510. Without overrides, the
harness uses the normal binding-library build helper and repository Python
classes. Local policy files/scripts under `build/` are work products; maintained
manifests and the test harness are checked in.

Native declarations and executable statements are checked unchanged. The
generator rank/shape validation changes are covered by independent rank-five/six
compiled fixtures and relevant existing generator regression tests. This bounded
integration uses focused checks; full `fpm test` and the full generator unit suite
are not rerun.
Linux/macOS checks are not performed. Regeneration is checked with:

```bat
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The earlier consistency check covered 1176 pipeline artifacts. Its scoped audit found
64 configured reduction bridge interfaces, six reachable native exports, zero
candidates and zero unresolved exports or source-inspection errors. The
Lambert group is outside this reduction-only audit scope. Audit counts
describe module/generic reachability rather than coverage
of every overload; that audit covered reviewed C transport through rank six.
The current rank-fifteen pipeline has 1191 artifacts.
Audit-only assumed-rank/SELECT RANK projections do not feed wrapper generation.
Source ASCII, Fortran column limits, local links, notices and the final diff
are checked. The historical whole-project inventory is not refreshed.
