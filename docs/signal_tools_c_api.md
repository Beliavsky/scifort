# Generated control, peak and waveform interfaces

This batch exposes all 27 native public numerical procedures in seven providers.
The reusable generator produces their Fortran bridges, C adapters, headers,
Python raw methods and shape guides. SciFort supplies reviewed configurations,
numerical implementations and Python conventions.

| Raw Python group | Methods | Native coverage |
| --- | ---: | --- |
| `signal_place_poles` | 2 | Real and conjugate-paired complex target poles for real systems |
| `signal_place_poles_mimo` | 1 | Low-level nullspace/determinant-improvement helper |
| `signal_partial_fraction` | 8 | Analog/digital expansion and inverse maps, real/complex coefficient variants |
| `signal_unique_roots` | 2 | Real/complex approximate root grouping and multiplicities |
| `signal_peaks` | 3 | Peak selection, prominences and widths with scalar/per-sample conditions |
| `signal_waveforms` | 5 | Real/complex chirps, polynomial sweeps, Gaussian pulses and cutoff time |
| `signal_periodic` | 6 | Scalar/per-sample sawtooth and square waves; one-/two-dimensional impulses |

## Python conveniences

`api.signal` adds 17 methods: `place_poles`, `residue`, `residuez`, `invres`,
`invresz`, `unique_roots`, `find_peaks`, `peak_prominences`, `peak_widths`,
`chirp`, `chirp_complex`, `sweep_poly`, `gausspulse`, `gausspulse_cutoff`,
`sawtooth`, `square` and `unit_impulse`. They choose native overloads, size
buffers, crop results and return independent arrays. Peak indices, prominence
bases, plateau edges, width intersections and impulse indices use zero-based
Python coordinates; integer result indices use `numpy.intp`. Raw C/Fortran
methods retain one-based coordinates.

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
peaks, properties = api.signal.find_peaks(
    [0., 1., 0., 2., 0., 1., 0.],
    prominence=(None, None), width=(None, None))
# peaks is [1, 3, 5]; requesting an open interval measures without filtering.

prominence_data = api.signal.peak_prominences(
    [0., 1., 0., 2., 0., 1., 0.], peaks)
widths = api.signal.peak_widths(
    [0., 1., 0., 2., 0., 1., 0.], peaks, prominence_data=prominence_data)

placement = api.signal.place_poles(
    [[0., 1.], [-2., -3.]], [[0.], [1.]], [-4., -5.])
# placement.gain_matrix is [[18., 6.]].
```

Peak intervals accept a scalar lower bound or a `(lower, upper)` pair. Either
endpoint may be a signal-length array or `None`; `(None, None)` requests the
property without filtering. Native integer controls, including distance, window
length and scalar plateau bounds, remain integers. Signals and active per-sample
bounds must be finite; invalid native calls raise `ValueError`. All ten
per-sample bound arrays can be supplied independently, with absence distinct
from an explicitly empty array. The generator uses reviewed local copies for
these optional arrays, avoiding exponential presence branching. An empty bound
is valid only when the signal is empty. Partial precomputed prominence data is
ignored by the raw native width method; the facade accepts a complete triple.

`PolePlacementResult` contains `gain_matrix`, `requested_poles`, `nb_iter`,
`rtol` and `det_transfer`. Requested poles preserve native input ordering. The
native algorithm does not return SciPy's computed-pole or transfer-basis fields.
MIMO initialization and sweep order differ from SciPy, so gains can differ while
placing the same closed-loop eigenvalues. The low-level helper assumes validated
finite data and conjugate pairs; its C policy additionally enforces shared square
state dimensions, matching pole count and nonempty state/control extents.

Partial fractions use descending analog polynomial powers and ascending digital
powers of `z**(-1)`. Root grouping preserves the native greedy grouping rule and
representative aliases. Inverse methods accept omitted or empty direct terms;
real residues/poles are promoted to the native complex representation in Python.
Repeated polynomial roots remain less accurate than simple roots in the native
solver. Tests use a square-root-epsilon relative bound for double-root
reconstruction and tighter bounds for ordinary distinct roots; these adapters
do not replace or change the native root algorithm.

Waveform conveniences preserve the input time-array shape. Periodic waves also
broadcast per-sample fractions in Python before calling the vector native API.
`chirp(..., complex=True)` and `chirp_complex` return the complex carrier;
`gausspulse` chooses requested quadrature/envelope return tuples. Raw Gaussian
calls always calculate both auxiliary arrays. Use `gausspulse_cutoff` for cutoff
time; this facade does not use SciPy's string-valued time argument. Impulses use
binary64 output and support the native one-/two-dimensional shapes; `idx='mid'`
selects the middle. Empty arrays and zero-sized impulse shapes retain native
behavior. The Fortran bridge aliases the native `shape` argument as `extents`,
preserving the native keyword and Python name while avoiding an intrinsic clash.

## Raw transport and configuration

C storage is caller-owned, contiguous and column-major. Complex arrays use
paired binary64 real/imaginary components. Optional input presence uses explicit
integer flags; characters use reviewed integer choice maps. No descriptors,
allocatable arrays or Fortran logical values cross C. Buffer shapes and
nonaliasing requirements follow each header and shape guide.

Record and allocated-output methods use capacities plus separate used extents;
capacity status 9 can report required sizes for retry. Array-valued functions
use exact output shapes: waveform length matches time length and impulse shape
matches the requested shape. Scalar functions have no dimensions. Native status
codes pass through; transport/capacity errors use 9. Optional-input copy allocation
failure uses 8 for `find_peaks`. Other native/intrinsic allocations retain their
native failure behavior. Read numeric outputs only after success; complex C
outputs are published only on success. Raw functions return integer status,
while convenience methods raise `ValueError` for nonzero status.

| Provider | Forwarding recipe | C policy | Shape guide |
| --- | --- | --- | --- |
| Pole placement | [recipe](../bindings/cabi_config/forwarding/signal_place_poles.json) | [policy](../bindings/cabi_config/signal_place_poles.json) | [shapes](signal_place_poles_shapes.md) |
| MIMO helper | [recipe](../bindings/cabi_config/forwarding/signal_place_poles_mimo.json) | [policy](../bindings/cabi_config/signal_place_poles_mimo.json) | [shapes](signal_place_poles_mimo_shapes.md) |
| Partial fractions | [recipe](../bindings/cabi_config/forwarding/signal_partial_fraction.json) | [policy](../bindings/cabi_config/signal_partial_fraction.json) | [shapes](signal_partial_fraction_shapes.md) |
| Root grouping | [recipe](../bindings/cabi_config/forwarding/signal_unique_roots.json) | [policy](../bindings/cabi_config/signal_unique_roots.json) | [shapes](signal_unique_roots_shapes.md) |
| Peaks | [recipe](../bindings/cabi_config/forwarding/signal_peaks.json) | [policy](../bindings/cabi_config/signal_peaks.json) | [shapes](signal_peaks_shapes.md) |
| Waveforms | [recipe](../bindings/cabi_config/forwarding/signal_waveforms.json) | [policy](../bindings/cabi_config/signal_waveforms.json) | [shapes](signal_waveforms_shapes.md) |
| Periodic waves | [recipe](../bindings/cabi_config/forwarding/signal_periodic.json) | [policy](../bindings/cabi_config/signal_periodic.json) | [shapes](signal_periodic_shapes.md) |

The [Python facade](../bindings/python/scifort/_signal_tools.py) and
[tests](../bindings/python/tests/test_signal_tools_c_api.py) contain only project
integration, conventions and references. Native constrained assumed-shape arrays
have readable shape definitions, including private numerical helpers. Source
changes add comments and recursive declarations; numerical arithmetic is unchanged.

## Validation

Focused tests cover every raw entry point and convenience method, simultaneous
per-sample filters, open intervals, cached prominence data, repeated poles,
zero-sized inputs, strided buffers, capacities, invalid parameters and concurrent
calls. References use installed SciPy, closed-loop eigenvalues and polynomial
reconstruction. Strict C11/C++11 clients compile all seven headers and evaluate a
chirp and all ten peak-filter arrays. Nine existing native regression programs
run against the same library. Generic generator tests separately cover all 1,024
ten-array presence combinations, ranks 1-3, real/complex/integer values, guards
and intrinsic-safe aliases.

After generation, run these focused checks from CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_signal_tools_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_signal_tools_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

Current validation uses GNU Fortran 17.0.0 (20261129 experimental) on Windows.
The checked profile uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses
`-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. The scope
covers these seven providers, their native dependencies and generated C/Python
paths. Unchanged numerical modules do not require another full-suite run for
this batch; a full `fpm test` remains required before release or merge.
