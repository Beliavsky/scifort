# Generated continuous and discrete simulation interfaces

All 70 native standalone LTI simulation overloads are callable through generated
C adapters and Python raw methods. Their numerical implementations remain in
[continuous simulation](../src/signal_continuous_simulation.f90) and
[discrete simulation](../src/signal_discrete_simulation.f90).

| Python group | Methods | Coverage |
| --- | ---: | --- |
| `signal_lsim` | 32 | SS/TF/ZPK input simulation and step/impulse responses, including mixed real/complex inputs, roots and gains |
| `signal_dlsim` | 38 | SS/TF/ZPK/SOS input simulation and step/impulse responses, including shared/independent multichannel SOS banks |

[Owned model interfaces](lti_models_c_api.md) provide equivalent operations on
continuous/discrete model handles and balanced-truncation results. These
standalone calls take coefficient arrays directly. Both interfaces preserve
native overload names, parameter order, statuses and optional-input defaults.
The `api.signal` facade does not yet include standalone simulation conveniences.

## Python example

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
result = api.signal_lsim.lsim_ss_real(
    a=[[-1.0]], b=[[1.0]], c=[[1.0]], d=[[0.0]],
    u=[[1.0], [1.0], [1.0], [1.0]], t=[0.0, 0.25, 0.5, 0.75],
    n_out_t1=4, n_out_y1=4, n_out_y2=1, n_out_x1=4, n_out_x2=1)
assert result.status == 0
nt = result.outputs["out_t_used1"]
ny = result.outputs["out_y_used2"]
time = result.outputs["out_t"][:nt].copy()
response = result.outputs["out_y"][:nt, :ny].copy()
```

Every result field has independent capacity arguments and used extents. Output
capacity defaults to zero, enabling required-size queries on valid calls. Retry
status 9 with sufficient capacities; used extents describe required storage.
Read numerical values only on status 0. Complex output buffers publish only on
success. Real outputs follow the existing adapter failure contract and may be
initialized or partial on failure. Native invalid-input and numerical-failure
codes remain distinct from bridge transport/capacity status 9.

## Shapes, state and times

Native SS arrays have shapes `a(ns,ns)`, `b(ns,nu)`, `c(ny,ns)` and `d(ny,nu)`.
Input simulation takes `u(nt,nu)` for SS systems and `u(nt)` for scalar TF/ZPK
or SOS methods. Initial SS/TF/ZPK state `x0(ns)` is optional. Its canonical
ordering for TF/ZPK calls comes from native realization conversion. Zero-state
SS realizations permit empty state extents. TF numerator/denominator lengths
are independent; successful native conversion is required for simulation.
ZPK methods permit empty root sets and preserve real/complex gain overloads.

SOS arrays have shape `(nsec,6)` with `nsec>=1` and denominator coefficient
`a0=1`. Scalar input state `zi` has shape `(nsec,2)`. Bank methods take
`u(nt,nch)`, with either a shared `(nsec,6)` array or independent
`(nsec,6,nch)` coefficients; their optional initial states have shape
`(nsec,2,nch)`. Simulation returns final SOS delays and pre-sample state history.
SS/TF/ZPK calls leave the SOS final-state field unallocated, represented by zero
used extents. Absent optional state means the native zero-state default;
a present empty state is independently checked against the required shape.

Continuous input times are finite, nonnegative, strictly increasing and equally
spaced; `interp` is a Python boolean selecting linear or zero-order input hold.
Continuous step/impulse times can be nonuniform. Automatic response grids preserve
the native pole-based selection and default sample count. Discrete calls require
a finite positive `dt`. A supplied discrete time vector matches input sample
count, has at least two finite increasing values and a nonnegative final time.
Native interpolation may change output row count. Capacity queries and used
extents preserve that behavior; do not assume input and output rows agree.
Step/impulse responses use a third axis for separate input-channel experiments.

All source procedures with constrained assumed-shape arrays have readable shape
comments and dimension definitions, including private helpers. Existing native
arithmetic is preserved. The SOS response helpers explicitly omit an absent
initial-state descriptor before calling the allocatable filtering function,
avoiding a compiler-dependent null-descriptor failure.

## C and generation

C arrays use contiguous column-major caller-owned storage. Complex buffers use
paired binary64 real/imaginary components. Optional inputs have explicit integer
presence flags, preserving absence versus present-empty arrays. Buffers must be
valid for their declared dimensions and must not overlap. No descriptors,
allocatable arrays or Fortran logical values cross the ABI.

- [Continuous forwarding recipe](../bindings/cabi_config/forwarding/signal_lsim.json),
  [C policy](../bindings/cabi_config/signal_lsim.json) and
  [shape guide](signal_lsim_shapes.md).
- [Discrete forwarding recipe](../bindings/cabi_config/forwarding/signal_dlsim.json),
  [C policy](../bindings/cabi_config/signal_dlsim.json) and
  [shape guide](signal_dlsim_shapes.md).
- [Python policy](../bindings/cabi_config/python.json) and
  [focused tests](../bindings/python/tests/test_lti_simulation_c_api.py).

The project-independent generator creates every bridge, C adapter, header,
Python raw method and shape guide. SciFort supplies these reviewed policies and
its numerical providers; the generator contains no LTI-specific logic.

## Validation

Focused checked and optimized tests exercise every overload, optional absence,
empty time inputs, capacity retries, protected complex buffers, independent
concurrent calls, initial states and interpolation. References include analytic
first-order responses and installed SciPy filtering/simulation; complex discrete
reference results use real/imaginary superposition because SciPy 1.15 discards
complex state in its discrete simulator. Strict C11/C++11 clients compile both
headers and verify a continuous SS response and a capacity failure. Eight native
simulation regressions plus six native model regressions run against the same
libraries.

From CMD, after generating interfaces:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_lti_models_c_api test_lti_simulation_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_lti_models_c_api test_lti_simulation_c_api -v
set SCIFORT_QUADRATURE_CHECKED=
```

The checked profile uses `-O0 -g -fcheck=all -fbacktrace -ftrapv`; the optimized
profile uses `-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Current validation uses GNU Fortran 17.0.0 (20261129 experimental) on Windows.
The focused scope covers the changed simulation providers, their model consumers
and generated interfaces. A full `fpm test` remains required before release or
merge.
