# Spatial, symmetric-IIR and Whittaker-Henderson interfaces

All 39 public numerical overloads in these three providers have generated
explicit-shape Fortran wrappers, C adapters/headers and raw Python methods.

| Raw Python group | Methods | Native coverage |
| --- | ---: | --- |
| `signal_spatial` | 30 | Order filters at ranks 1/2/3 for integer/real samples and integer/real/logical footprints; 12 mixed integer/real/complex separable FIR overloads |
| `signal_symiir` | 8 | First-/second-order real/complex symmetric-IIR filters for vectors and row sequences |
| `signal_whittaker` | 1 | Fixed or REML-selected penalized smoothing with optional weights and difference order |

Native source and reviewed forwarding policies:
[spatial](../src/signal_spatial.f90),
[spatial policy](../bindings/cabi_config/forwarding/signal_spatial.json),
[symmetric IIR](../src/signal_symiir.f90),
[IIR policy](../bindings/cabi_config/forwarding/signal_symiir.json),
[Whittaker](../src/signal_whittaker.f90),
[Whittaker policy](../bindings/cabi_config/forwarding/signal_whittaker.json).
The [Python convenience layer](../bindings/python/scifort/_spatial_filters.py)
selects overloads and provides a named smoothing result. Numerical statements
and native public signatures are unchanged.

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
ordered = api.signal.order_filter([3, 1, 4, 2], [True, True, True], 1)
image = np.arange(20.0).reshape(4, 5)
filtered = api.signal.sepfir2d(image, [0.25, 0.5, 0.25], [1.0])
x = np.sin(np.arange(80.0) / 3.0)
first = api.signal.symiirorder1(x, c0=0.5, z1=0.2)
second = api.signal.symiirorder2(x, r=0.2, omega=1.0)
fit = api.signal.whittaker_henderson(x)  # automatic REML penalty
fixed = api.signal.whittaker_henderson(x, lamb=fit.lamb)
assert np.allclose(fit.x, fixed.x)
```

Views and non-native byte order are accepted; array results own their data.
Integer samples retain the native C-int range for order/separable filters.
Out-of-range integers raise an error before conversion. Complex samples are
supported by separable and IIR filters; order filters require real/integer data.
Real/complex results use binary64 precision. Conveniences raise `ValueError`
for nonzero native/transport status; raw methods expose status and outputs.

## Spatial contracts

`order_filter(x, domain, rank)` accepts equal array ranks 1 through 3. Signal
extents may be empty. Every domain extent must be positive and odd, with at
least one active entry. Integer/real domains select nonzero entries; boolean
domains select true entries. The order is zero-based, between zero and the
active-entry count minus one. Samples beyond the signal are zero padded.
Output shape and integer/real category match the input. Behavior for NaN data
is inherited from the native selection algorithm; no new NaN ordering is promised.

`sepfir2d(x, hrow, hcol)` accepts a nonempty matrix and nonempty odd-length tap
vectors. Taps can be real or complex independently of the matrix category.
Horizontal taps act along the second axis; vertical taps along the first.
The boundary repeats edge samples (half-sample symmetric reflection), including
for taps longer than an image dimension. The result is real unless the image or
either tap vector is complex. Integer input images produce real/complex results.

Raw logical-footprint overloads accept integer buffers encoded as **0 false,
1 true**. Other integers return status 9 before the native call. Generated
bridges allocate local default-logical arrays and convert elementwise; no
compiler logical representation or array descriptor crosses the ABI. Python
conveniences perform boolean encoding. Raw integer/real footprint overloads
retain their native nonzero-selection behavior.

## Symmetric-IIR contracts

The SciPy-style `symiirorder1`/`symiirorder2` methods preserve the separate
native validation and convergence checks. They differ from the lower-level
[symmetric spline helpers](signal_spline_c_api.md), which require explicit
boundary tolerance and return complex vectors.

| Method | Parameters |
| --- | --- |
| `symiirorder1(signal, c0, z1, precision=None)` | Finite numerator `c0`; stable real pole `abs(z1)<1` |
| `symiirorder2(signal, r, omega, precision=None)` | Finite radius/angle; `abs(r)<1`; for nonzero radius, at least two samples and `abs(sin(omega))>=1e-12` |

Input is a nonempty finite vector or a matrix of independent sequences along
the second axis. Both matrix extents must be positive. Default precision is
`1e-11`; finite nonpositive supplied precision selects that default, and a
positive supplied precision must be below one. The native tail must decay
sufficiently within the available sequence: short sequences or slowly decaying
poles can return status 2. Zero radius in the second-order filter returns the
input, including a singleton sequence. Results retain the input shape and
real/complex category. Matrix results are tested against independent SciPy
vector calls along rows.

## Penalized smoothing

`whittaker_henderson(signal, lamb=None, order=None, weights=None)` returns
`WhittakerResult(x, lamb)`. The difference order defaults to 2, must be in 1..12,
and must be smaller than the signal length. A supplied penalty must be finite
and nonnegative; omission invokes the existing native REML selection.
Weights default to ones, must match the signal length, and must be finite and
nonnegative. Nonfinite observations are permitted only at exactly zero weight.
Singular systems return status 2. The returned `lamb` records the actual penalty.
No installed SciPy 1.15 reference is available for this newer smoothing method;
tests use an independent dense penalized solve plus native REML regression and
refitting identities.

The raw result uses a caller-provided capacity `n_value1`. On success,
`value_used1` gives the valid sample count, and `penalty` gives the selected
penalty. Insufficient capacity returns status 9 and reports the required count.
Only the first `value_used1` elements are part of the result. Other filters use
exact output dimensions equal to their successful native result dimensions.

## C buffers and validation

Headers: [spatial](../include/scifort_generated_signal_spatial.h),
[IIR](../include/scifort_generated_signal_symiir.h),
[smoothing](../include/scifort_generated_signal_whittaker.h).
All buffers are contiguous and column-major, with valid non-NULL pointers even
for empty or absent optional buffers. Buffers must not overlap. Complex values
use interleaved real/imaginary doubles. Optional presence flags preserve native
defaults. Status 0 is success; 1 is native invalid input; 2 is native IIR
nonconvergence or a singular smoothing system; 9 is invalid transport, encoding
or result shape/capacity; 8 is logical-transport allocation failure. Only
successful output data are meaningful. Complex caller outputs remain unchanged
on errors under the existing adapter publication contract.

[Tests](../bindings/python/tests/test_spatial_filter_c_api.py) cover all 39 raw
methods, five conveniences, SciPy references, independent dense solves,
layouts/byte order, empty extents, logical codes, missing observations,
convergence, exact/capacity results, concurrency and strict C11/C++11 clients.
The native spatial/public-spatial and Whittaker REML programs run against the
affected dependency closure. Checked and optimized validation uses GNU Fortran
17.0.0 20261129 (experimental), with no numerical arithmetic changes.

Run the focused production tests from CMD after regeneration:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_spatial_filter_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_spatial_filter_c_api -v
```

Checked flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags are
`-O3`, both with Fortran 2018 and implicit-interface errors. The full numerical
suite is reserved for the repository's merge/release gate and changes with
broader numerical effects.
