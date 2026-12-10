# Sampled and fixed quadrature interfaces

The generated C adapters in [quadrature_generated.f90](../src/c_api/generated/quadrature_generated.f90)
call the native [quadrature module](../src/integrate/quadrature.f90) through a
[small bridge](../src/c_api/quadrature_bridge.f90). The
[manifest](../bindings/cabi_config/quadrature.json) owns symbol and shape policies;
no integration formulas are implemented in the generator. C declarations are in
[scifort_generated_quadrature.h](../include/scifort_generated_quadrature.h), also
included by the aggregate header. Reviewed transport dimensions are recorded in
[quadrature_shapes.md](quadrature_shapes.md).

| Native method | C symbol | Python facade method |
| --- | --- | --- |
| `trapezoid` | `scifort_trapezoid_f64` | `api.integrate.trapezoid` |
| `simpson` | `scifort_simpson_f64` | `api.integrate.simpson` |
| `cumulative_trapezoid` | `scifort_cumulative_trapezoid_f64` | `api.integrate.cumulative_trapezoid` |
| `cumulative_simpson` | `scifort_cumulative_simpson_f64` | `api.integrate.cumulative_simpson` |
| `romb` | `scifort_romb_f64` | `api.integrate.romb` |
| `fixed_quad` | `scifort_fixed_quad_f64` | `api.integrate.fixed_quad` |
| `newton_cotes(integer)` | `scifort_newton_cotes_order_f64` | `api.integrate.newton_cotes` |
| `newton_cotes(nodes)` | `scifort_newton_cotes_nodes_f64` | `api.integrate.newton_cotes` |

`api.quadrature` provides the generated low-level methods. `api.integrate` adds
Python optional-coordinate and initial-value conventions. Both return
`ArrayResult` objects with integer `status` and an `outputs` dictionary. These
interfaces are one-dimensional; NumPy axes/broadcasting and vector-valued callback
integration are not provided by this batch. Adaptive `quad`/`quad_vec` interfaces
remain separate work.

```python
# api is an existing scifort.Scifort instance.
import numpy as np
x = np.linspace(0., 1., 9)
result = api.integrate.simpson(x*x, x)
assert result.status == 0
print(result.outputs['value'])

cumulative = api.integrate.cumulative_simpson(x*x, x, initial=0.)
fixed = api.integrate.fixed_quad(lambda t: t**8, 0., 1., n=5)
rule = api.integrate.newton_cotes(4)
```

## Buffer, shape and status contracts

All arrays use contiguous binary64 storage. Buffers and scalar-output pointers
must be valid and non-null, even for zero extents. Inputs and outputs must not
overlap. C arrays have explicit lengths; callers own their memory. Python accepts
strided and non-native-endian input arrays through generated staging and checks
supplied output-buffer dimensions, writability and overlap. Structured annotations
verify transport dimensions; conditional requirements below are reviewed bridge
checks, not automatically proved conditional assertions.

Status codes are 0 for native success, 1 for invalid extents or mismatched shapes,
2 for invalid arguments and 3 for native numerical failure. A null integrand has
status 1. Invalid generated extents/null callbacks leave outputs unchanged; bridge
or native validation failures leave non-status outputs undefined. Numerical NaNs
and infinities may accompany status 0, following the native API.

- For sampled integrals, `n=size(y)` and coordinate length `p` is zero to omit
  coordinates, otherwise `p=n`. Explicit coordinates take precedence over `dx`.
  Python `x=None` and an empty coordinate vector both mean omitted coordinates.
  `dx` defaults to 1. Coordinates are used in their supplied order; they are not
  sorted. Trapezoid accepts empty samples and returns zero; Simpson requires at
  least one sample. Repeated/decreasing coordinates follow native formulas.
- Cumulative methods require `n>=1`. `has_initial` must be 0 or 1; output length
  must be `m=n-1+has_initial`. Python derives this length from `initial=None`
  (omitted) or a scalar (present). Cumulative trapezoid permits only initial zero;
  cumulative Simpson adds an arbitrary initial scalar. Simpson requires strictly
  increasing explicit coordinates for `n>1`. Native uniform-spacing behavior,
  including zero/negative spacing, is retained. Empty samples return status 1;
  one sample gives zero outputs without an initial value, or just the initial value.
- Romberg requires `n=2**k+1`, `k>=0`, with equally spaced samples. Spacing defaults
  to 1. Invalid counts return status 1; no coordinate vector is accepted.
- Fixed Gaussian quadrature accepts finite bounds, reversed or equal bounds, and
  integer order at least one (Python default 5). It returns a value, with no error
  estimate or adaptive stopping criterion. The native rule still invokes the
  callback for equal bounds. Callbacks receive one scalar integration point and
  return one real scalar. C signature is `double f(double x, void *context)`;
  context may be null, must remain live during the call and is never retained.
  Callbacks must not unwind across Fortran. Python defers and re-raises the original
  exception; subsequent callback invocations return NaN without reentering user
  code. Callback side effects outside result buffers cannot be rolled back. Native
  and bridge callback paths explicitly permit recursion. Independent concurrent
  calls are supported; shared user state requires caller synchronization.
- The order-based Newton-Cotes C entry infers order `m-1` from the weight-buffer
  length, `m>=2`. Python accepts an integer order and allocates `m=order+1`.
  The node-based entry takes `m>=2` relative positions with endpoints 0 and `m-1`;
  weights have the same length. `equal=0` auto-detects equal spacing;
  `equal=1` requests the native equal-spacing rule even when interior positions
  differ. General-node calculations retain native conditioning/failure behavior.
  The bridge rejects short node vectors before native endpoint indexing. Returned
  weights and `error_coeff` follow the native relative-node normalization.

## Focused validation

[Python integration tests](../bindings/python/tests/test_quadrature_c_api.py)
compile only the generated quadrature dependency closure, then exercise all eight
symbols. Tests compare every symbol with direct native calls in a
[Fortran program](../test/test_quadrature_c_api.f90), use installed SciPy reference
values, and compile the same [client](../bindings/cabi_config/tests/fixtures/quadrature_client.c)
as strict C11 and C++11. Other cases cover empty/singleton inputs, nonuniform,
reversed and repeated coordinates, initial values, output lengths, invalid
options, NaNs/infinities, input layouts, buffer overlap, callback failures,
recovery, nesting and independent concurrency.

CMD commands:

```text
set PYTHONPATH=bindings/python;bindings/python/tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_quadrature_c_api.py -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_quadrature_c_api.py -v
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked Fortran flags are `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized flags
are `-O3`. Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 clients use `-Wall -Wextra -Werror`.

The output-only Newton-Cotes entry exposed a generic Python emitter syntax error
when no native inputs preceded the requested output dimensions. The emitter now
joins a single list of entries, including an empty native-input list. The
independent `test_output_only_arrays.py` fixture covers this case with two output
dimensions. Focused generator commands used for the changed emitter are:

```text
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_output_only_arrays.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_python_arrays.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_rank_three_outputs.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_array_functions.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_complex_arrays.py -v
build\cabi-generator-venv\Scripts\python.exe -m unittest discover -s tools/cabi_generator/tests -p test_optional_arrays.py -v
```

Native numerical statements and license notices are preserved; only comments and the explicit recursion attribute
on `fixed_quad` change. This bounded wrapper change does not require repeating
unrelated numerical tests. A full `fpm test` remains required before release/merge.


Local validation on Windows used GNU Fortran/GCC/G++ 17.0.0, experimental
20261129, Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3. All 19 focused generator
tests passed. All seven integration tests passed in each checked and optimized
build, including exact native/C agreement for every symbol and strict C11/C++11
clients. The integration closure contains 12 sources of the 873-source production
plan. Verification checked all 1267 pipeline artifacts with zero cache misses;
the complete generated Python module/runtime also passed syntax validation.
Source ASCII, Fortran line lengths, new documentation links and preserved native
numerical statements were checked. These results do not establish macOS/Linux
portability or full `fpm test` coverage.
