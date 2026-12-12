# Analog response and bilinear interfaces

Eighteen generated C/Python entry points complete the current analog-response,
bilinear-map and elliptic-prototype providers:

| Raw Python group | Methods | Coverage |
| --- | ---: | --- |
| `signal_analog` | 13 | Real/complex TF responses, eight ZPK category combinations, frequency grids and polynomial roots |
| `signal_bilinear` | 4 | Real/complex TF maps and real/complex-gain ZPK maps |
| `signal_ellipap` | 1 | Normalized elliptic analog prototype |

The C adapters, headers and raw NumPy methods are generated from the consuming
SciFort policies. Native Fortran routines retain their assumed-shape arguments;
the generated C boundary uses explicit extents and caller-owned storage.

## Python convenience methods

```python
w, h = api.signal.freqs([1.0], [1.0, 1.0], worN=200)
w, h = api.signal.freqs_zpk([], [-1.0], 1.0, worN=[0.1, 1.0, 10.0])
b, a = api.signal.bilinear([1.0], [1.0, 1.0], fs=2.0)
z, p, k = api.signal.bilinear_zpk([], [-1.0], 1.0, fs=2.0)
z, p, k = api.signal.ellipap(4, 1.0, 40.0)
roots = api.signal.polynomial_roots([1.0, 3.0, 2.0])
```

`freqs`, `freqs_zpk`, `findfreqs`, `bilinear`, `bilinear_zpk`, `ellipap` and
`polynomial_roots` choose output extents before evaluation and return cropped,
independently owned arrays. `polynomial_roots` is a SciFort extension. The
optional denominator of `freqs`, defaulting to `[1]`, is also a SciFort extension.
Its optional Python `plot` callable receives the completed `(w,h)` arrays; it
does not cross the C ABI. An exception from that callable propagates normally.

Automatic response grids use the native frequency-selection algorithm, with
200 points when `worN` is omitted or `None`. Explicit real grids may be empty,
descending or strided; their values are not reordered. A zero bin count maps to
an explicit empty grid. Automatic grids and `findfreqs` require a positive point
count. Angular frequencies are in rad/s. TF coefficient vectors are independent
and nonempty; response methods default the absent denominator to `[1]`.
Root lists may be independently sized and empty. Automatic-grid selection can
fail for an unsuitable root configuration; callers can supply an explicit grid.
Singular responses retain the native nonzero status, which the facade raises
as `ValueError` rather than publishing a partial response.

The bilinear methods perform no prewarping. Native TF substitution allows
`max(size(b),size(a))-1 <= 32`; leading zeros still count. ZPK substitution
requires `0 <= size(z) <= size(p) <= 128`. Its output has one zero and one pole
per input pole, filling relative-degree zeros at `-1`. Empty root lists represent
a constant gain. A finite positive sample rate is required; TF substitution
defaults to `fs=1`, while ZPK substitution requires an explicit sample rate.
Existing native intermediate-scaling limits still apply.

`ellipap` supports orders 0..20 and `0 < rp < rs <= 100` dB. Root results are
always one-dimensional arrays. In particular, the native order-one pole array
is retained even when a SciPy version returns that pole as a scalar.

## Raw status and buffer contracts

Raw response and prototype records use `out_<field>` buffers and
`out_<field>_used<axis>` extents. Raw `findfreqs` instead returns `values` in an
exact-size buffer of the requested grid length. Insufficient or inconsistent
result extents return status 9. Native nonzero status codes are preserved.
Complex arrays use paired real/imaginary storage with Fortran column-major
layout, without exposing compiler descriptors or complex representation.

The root helper has **two separate results to check**:

- `status` reports transport/capacity success or failure.
- `ok` reports whether the native numerical operation succeeded; C uses integer
  values 0/1, and Python returns the corresponding logical value.

`roots_used1` reports the allocated result extent; use those entries only when
both `status == 0` and `ok` is true. A valid transport can have `status == 0`
and `ok == false`. Empty or nonfinite coefficients return an empty root array
and a false numerical flag. An all-zero polynomial retains the native
convention of a successful empty list. Failed estimates are not usable. The
convenience helper raises `ValueError` when the numerical flag is false.

All C pointers must address valid, correctly aligned storage; supply a valid
dummy address for zero-length arrays. Output storage must be disjoint from
inputs and other outputs, and concurrent calls must own separate output buffers.
Read-only inputs may be shared. Reviewed provider/helper call chains
are recursive and contain no new global mutable state.

The [analog](signal_analog_shapes.md), [bilinear](signal_bilinear_shapes.md) and
[elliptic prototype](signal_ellipap_shapes.md) contracts list exact C argument
order, optional-presence flags, string enumeration and buffer dimensions.
See the [filter-design guide](filter_design_c_api.md) for the related methods.

Focused tests cover all 18 raw methods against public SciPy outputs, TF/ZPK
identities, empty and invalid inputs, native/C bitwise root agreement, logical
status transport, strided arrays, concurrent callers and strict C11/C++11 clients.
The root client also runs with bounds checks and floating-point traps. Tests
call installed SciPy; they import no SciPy numerical implementation.
