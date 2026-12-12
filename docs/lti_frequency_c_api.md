# Generated LTI frequency interfaces

The `signal_lti_frequency` group exposes 55 C/Python methods: all 46 native
frequency/Bode and plan-preparation procedures, two plan lifecycle methods,
and seven read-only plan properties. Real/complex TF, ZPK and SISO state-space
overloads are included, along with direct and prepared MIMO sweeps.

The [forwarding recipe](../bindings/cabi_config/forwarding/signal_lti_frequency.json),
[C policy](../bindings/cabi_config/signal_lti_frequency.json) and
[Python policy](../bindings/cabi_config/python.json) drive the reusable generator.
Numerical algorithms remain in [the native provider](../src/signal_lti_frequency.f90).
Its constrained public and private array arguments have readable shape comments.
The [generated shape guide](signal_lti_frequency_shapes.md) describes transport
extents and capacities.

## Python convenience methods

`api.signal` provides `freqresp`, `bode`, `dfreqresp`, `dbode`,
`freqresp_mimo`, `bode_mimo`, `dfreqresp_mimo`, `dbode_mimo` and
`prepare_mimo_frequency`. Results are cropped, independently owned NumPy arrays.

```python
w, h = api.signal.freqresp(([0.2, 1.0], [1.0, 3.0, 2.0]), w=[0.2, 0.5, 1.1])
w, magnitude, phase = api.signal.bode(([0.2, 1.0], [1.0, 3.0, 2.0]), n=100)
w, h = api.signal.dfreqresp(([0.2], [1.0, -0.5], 0.1), n=100)
```

Analog systems are TF pairs, ZPK triples or A,B,C,D quadruples. Digital SISO
methods accept SciPy-style tuples ending in the sampling interval. Alternatively,
give a bare representation and pass `dt` explicitly; this disambiguates TF and
ZPK triples. A bare TF pair defaults to interval 1. State-space SISO methods
require one input and one output. Polynomial coefficients use descending s/z
powers, including the relative degree of digital transfer functions.

Analog frequencies are radians/second. Digital input frequencies and the
`dfreqresp` result axis are radians/sample; `dbode` divides that axis by `dt`
to return radians/second. Magnitudes are decibels and unwrapped phases are
degrees. Explicit frequency vectors may be empty. Automatic counts must be
positive. Native automatic state-space grids may differ from SciPy's grids;
an explicit `w` selects the same evaluation points for comparisons.

## Reusable MIMO plans

MIMO methods and reusable plans are SciFort extensions. They return response,
magnitude and phase arrays in `(output,input,frequency)` order. Python channel
indices are zero-based; raw methods retain native one-based indices. Selections
may reorder and repeat channels, but cannot be empty or out of range.

```python
with api.signal.prepare_mimo_frequency(A, B, C, D, solver="hessenberg") as plan:
    w, h = plan.freqresp(w=[0.2, 0.5, 1.1], inputs=[1, 0, 1], outputs=[0])
    w, mag, phase = plan.dbode(n=100, dt=0.1)
    actual_solver = plan.actual_solver
```

Plan preparation supports `hessenberg` and `schur`. The native Schur option
can fall back to its Hessenberg reduction; `actual_solver` reports the method
actually retained. Direct matrix sweeps also accept `auto` and `direct`.
Plans expose state/input/output counts, copied analog grid bounds and copied
reduced H,B,C,D matrices. Closing a plan invalidates its handle; context managers
close it automatically. Plans belong to the API owner that prepared them.

## C ownership and error behavior

Include [the provider header](../include/scifort_generated_signal_lti_frequency.h)
or [aggregate header](../include/scifort_generated.h). The generator creates a
stable opaque box; the original native plan and its descriptors stay inside
Fortran. Create, prepare, use and destroy each box with the matching library and
factory. C callers must not forge pointers, mix handle types or reuse stale
aliases. Destruction nulls the owning slot; repeated null destruction succeeds.

Preparation uses the generator's `owned_result` protocol. A native function
constructs a trial value, and only native success replaces the old plan with
`move_alloc`. Failed preparation leaves the previous plan intact. Allocation
failure in the bridge reports 8; allocation inside native routines retains
native behavior. No module-global object registry or hidden mutable state is used.
C callers synchronize preparation/destruction against use of the same box;
independent plans and shared read-only plans can be evaluated concurrently.
Python handles provide type/lifetime checks and synchronized access.

Array storage is contiguous column-major, caller-owned and nonoverlapping.
Complex values use pairs of binary64 real/imaginary components. Optional inputs
have integer presence flags; absent and present-empty arrays remain distinct.
Result capacities are explicit, with used extents reported separately. Status
0 means usable results; native invalid/singular codes remain unchanged. Status
9 denotes invalid transport, handle checks or insufficient capacity. Complex
output buffers are published only on success. Capacity failures can report
required extents without changing an existing plan. Read numeric results only
on status 0. The adapters preserve existing native status and singularity policy.

## Validation

[Focused tests](../bindings/python/tests/test_lti_frequency_c_api.py) cover all
46 native entry points, all seven properties and lifecycle operations, SciPy SISO
comparisons, independent resolvent references, solver strategies, selections,
layouts, empty grids, failure rollback, capacity retries, protected output
buffers, independent/shared-plan concurrency and strict C11/C++11 clients.
[Native/C bit tests](../test/test_signal_frequency_interfaces.f90) and the existing
native SISO, high-order resolvent, MIMO, prepared-plan and Schur regressions run
against checked and optimized libraries.
