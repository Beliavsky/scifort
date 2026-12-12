# Generated continuous and discrete LTI models

The generated C and Python interfaces expose 72 native model entry points,
12 read-only discrete-model properties and four shared ownership operations:
88 raw methods in total.

| Python group | Methods | Coverage |
| --- | ---: | --- |
| `lti_model_ownership` | 4 | Continuous/discrete create and destroy |
| `signal_clti` | 37 | Eight real/complex TF, ZPK and SS constructors; 29 model methods |
| `signal_dlti` | 47 | Eight constructors, 27 model methods and 12 stored-value properties |

The native [continuous](../src/signal_clti.f90) and
[discrete](../src/signal_dlti.f90) APIs retain their assumed-shape inputs and
numerical behavior. The generator emits the bridges, C adapters, headers,
Python methods and shape guides from reviewed project configuration. Numerical
algorithms and project policies remain outside the reusable generator.

## Python use

Create live destination handles before constructors or model-producing methods.
A successful call replaces the destination value; failure preserves its previous
value. Conversion methods `to_ss`, `to_tf` and `to_zpk` return models through a
destination handle. They do not return coefficient tuples. Continuous
`to_discrete` produces a discrete handle usable directly by the other group.

```python
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
a = api.lti_model_ownership.continuous_create()
d = api.lti_model_ownership.discrete_create()
assert a.status == d.status == 0
analog, digital = a.outputs["handle"], d.outputs["handle"]
try:
    result = api.signal_clti.clti_ss_real(
        a=[[-1.0]], b=[[1.0]], c=[[1.0]], d=[[0.0]], destination=analog)
    assert result.status == 0
    assert api.signal_clti.to_discrete(analog, 0.25, destination=digital).status == 0
    result = api.signal_dlti.freqresp(
        digital, w=[0.2, 0.5, 1.1],
        n_out_frequencies1=3, n_out_response1=3)
    assert result.status == 0
    used = result.outputs["out_response_used1"]
    response = result.outputs["out_response"][:used].copy()
finally:
    analog.close()
    digital.close()
```

These are generated raw methods with explicit output capacities. The high-level
`api.signal` facade does not yet provide an object-oriented model API. Scalar
queries return `outputs["value"]`. Numeric records are flattened into arrays,
scalars and used extents; crop every capacity buffer before reading its values.
Matrix-valued `controllability` and `observability` use exact output dimensions
`n_values1` and `n_values2`, without separate used extents. SISO and MIMO time
responses include actual time and state arrays. Some native paths leave final
simulation state unallocated; its reported used extent is then zero.

Discrete properties expose copies of stored status, sampling interval,
representation, numerator, denominator, zeros, poles, gain, and A/B/C/D arrays.
Only fields populated for the stored representation are meaningful. Stored
coefficient arrays are not a substitute for conversion. Unallocated stored
arrays report zero used extents, and a blank handle has native status 1.

## Methods and contracts

Both model groups support frequency/Bode sweeps, real/complex vector and matrix
input simulation, step/impulse responses, stability and dimension queries,
series/parallel/append/feedback interconnections, input/output selection,
minimal realizations, controllability/observability matrices and Gramians.
The continuous group also supports discretization. Parameter names, overload
selection, native status codes and optional-input presence remain explicit.
Selections use native one-based indices; frequencies are rad/s for continuous
models and radians/sample for discrete models.

Continuous input simulation requires a uniform time grid; continuous step and
impulse responses permit increasing nonuniform grids. Discrete simulation may
resample supplied times, so its output row count can differ from the input row
count. Automatic-grid response calls also require sufficient output capacity.
Consult the native procedure comments and generated shape guides for each call.

A shared Fortran ownership registry supplies the exact box types for both
providers. C passes opaque pointers, never compiler descriptors or native model
layouts. Arrays are contiguous column-major and nonoverlapping; complex C
buffers store paired binary64 real/imaginary components. Caller-provided handles
must be live, correctly typed and from the same library. Destination handles
cannot alias model inputs. Python enforces these checks and locks handle access.
C callers synchronize modification/destruction against reads of the same handle.
Independent models may be used concurrently.

Status 0 indicates success; native nonzero completion codes pass through.
Bridge transport/capacity failures use 9 and bridge allocation failures use 8.
Read numeric outputs only after success, except reported capacity requirements.
Allocation failure inside native algorithms retains native behavior. Native
resource allocation and conversion can fail even when the original model is
valid. For controllability/observability the bridge first checks a read-only
state-space conversion, avoiding evaluation of an unallocated array function
result. It preserves improper transfer functions as valid frequency models.
A valid zero-state SS model returns empty matrices successfully.

Both `balanced_truncate` methods return a reduced model through a live
`destination` handle, together with `out_hsv`, its used extent and
`out_error_bound`. The discrete method also returns the state transform and
inverse projection with separate capacities and used extents. The generator
checks record completion, nested model completion and all diagnostic capacities
before replacing the destination. Native errors and capacity failures preserve
the previous destination and the original source model. Use a distinct source
and destination. Real diagnostic failure buffers retain the ordinary adapter
contract; read their numerical contents only after success.

The [standalone simulation interfaces](lti_simulation_c_api.md) expose all
70 native overloads without requiring model handles.

## Configuration and validation

- [Shared registry](../bindings/cabi_config/forwarding/lti_model_ownership.json)
  and [ownership C policy](../bindings/cabi_config/lti_model_ownership.json).
- [Continuous forwarding](../bindings/cabi_config/forwarding/signal_clti.json),
  [C policy](../bindings/cabi_config/signal_clti.json) and
  [shape guide](signal_clti_shapes.md).
- [Discrete forwarding](../bindings/cabi_config/forwarding/signal_dlti.json),
  [C policy](../bindings/cabi_config/signal_dlti.json) and
  [shape guide](signal_dlti_shapes.md).
- [Python policy](../bindings/cabi_config/python.json) and
  [focused tests](../bindings/python/tests/test_lti_models_c_api.py).

Focused checked and optimized tests exercise all 72 native entry points, the
12 properties, ownership, analytic frequency/time/Gramian references, cross-group
conversion, rollback, capacities, empty grids, invalid/uninitialized models,
zero-state models, concurrency and strict C11/C++11 clients. Six existing native
model regression programs cover simulation, Gramians, reduction and
interconnections against the same libraries. Existing headers and generated
Python method specifications are checked for compatibility.

Run the focused tests from CMD after regenerating the interfaces:

```bat
set PYTHONPATH=bindings\python
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_lti_models_c_api.py -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_lti_models_c_api.py -v
set SCIFORT_QUADRATURE_CHECKED=
```

The first profile uses bounds/runtime checks; the second uses `-O3`. Both use
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. The current Windows
validation used GNU Fortran 17.0.0 (20261129 experimental). These focused tests
cover the four changed native providers and their generated integration paths;
unchanged numerical modules do not need another full-suite run for this batch.
A full `fpm test` remains required before a release or merge.
