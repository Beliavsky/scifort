# Elementary, statistical-legacy and paired-beta interfaces

The generated C ABI and Python interface expose the following existing native
methods. Numerical work remains in Fortran; the reusable generator is unchanged.

| Python group | Methods |
| --- | --- |
| `api.elementary` | `agm`, `cbrt`, `cosdg`, `cosm1`, `cotdg`, `diric`, `exp10`, `exp2`, `huber`, `pseudo_huber`, `radian`, `round`, `sinc`, `sindg`, `tandg` |
| `api.statistical_legacy` | `kolmogi`, `kolmogorov`, `smirnov`, `smirnovi`, `tklmbda` |
| `api.beta_pairs` | `incomplete_beta_xy`, `incomplete_beta_xy_array`, `beta_inverse_xy`, `beta_inverse_xy_array` |

Each of the twenty scalar functions has scalar, uniform-parameter bulk and
elementwise C symbols: `scifort_<name>_f64`, `scifort_<name>_vec_f64` and
`scifort_<name>_elementwise_f64`. Together with the four paired-beta methods,
this batch adds 64 C symbols and 24 Python methods. See the generated headers
for [elementary functions](../include/scifort_generated_elementary.h),
[statistical helpers](../include/scifort_generated_statistical_legacy.h) and
[paired beta results](../include/scifort_generated_beta_pairs.h).

## Scalar and broadcast calls

Argument order follows the native procedures and SciPy. `n` in `diric`,
`smirnov` and `smirnovi` crosses this scalar C boundary as a binary64 number.
It must be finite, positive, integer-valued and representable as a default
Fortran integer (maximum 2,147,483,647 in the tested build). Validation precedes
integer conversion. Invalid entries return NaN; other elements are still
evaluated. No truncation or conversion of NaN/infinity to an integer occurs.

Python accepts NumPy broadcast arguments and a validated `out` array:

```python
import numpy as np

api.elementary.huber(2.0, np.array([-3.0, 0.0, 3.0]))
api.elementary.diric(np.array([[0.0], [0.4]]), np.array([2.0, 3.0, 5.0]))
api.statistical_legacy.smirnov(np.array([5.0, 24.0]), 0.3)
api.elementary.sinc(np.array([0.0, 0.5]), out=np.empty(2))
```

Angles in `sindg`, `cosdg`, `tandg` and `cotdg` are in degrees; `cosm1`
uses radians, and `radian(d,m,s)` converts degree/minute/second components.
`sinc(x)` means `sin(pi*x)/(pi*x)`, including its limit at zero.
`round` chooses even integers at ties and returns a real value.

The statistical helpers return survival probabilities or their inverses,
except `tklmbda`, which returns a Tukey-lambda CDF. Native endpoint conventions
are preserved, including `kolmogorov(y)=1` for negative `y` and the native
zero-scale pseudo-Huber result. Negative loss scales produce infinity.
Invalid numeric arguments otherwise follow the selected native function;
call-level status does not report every numerical NaN or infinity.

## Complementary beta coordinates

`incomplete_beta_xy(a,b,x,y)` returns `p`, `q`, `logp` and `logq`, with `p`
the lower regularized incomplete-beta probability and `q` its upper tail.
`beta_inverse_xy(a,b,p,q)` returns both root coordinates `x` and `y`.
These paired methods are **SciFort extensions** to the Python interface:
they expose existing native paired results rather than a SciPy method name.

The two shapes must be finite and positive. Each coordinate/probability must
be finite and in `[0,1]`; its pair must sum to one within four binary64
epsilons. Supply the small coordinate directly, rather than computing it by
subtracting a rounded large coordinate from one. For example, `x=1` and
`y=1e-30` retain a nonzero upper tail, and `p=1`, `q=1e-30` retain a nonzero
complementary root. Interior calls forward to the existing native algorithms;
true endpoints are handled before calling their interior kernels.

```python
r = api.beta_pairs.incomplete_beta_xy(1.0, 2.0, 1.0, 1e-30)
assert r.status == 0
assert r.outputs["q"] > 0

r = api.beta_pairs.beta_inverse_xy(2.0, 3.0, 1.0, 1e-30)
assert r.outputs["y"] > 0
```

The `_array` methods require rank-one, equally sized arrays for **every**
input and output. `count = size(a) >= 0`; empty batches are permitted.
The native assumed-shape bridge declarations carry readable shape comments
and reviewed `@dimension`/`@require` annotations. Generated explicit-shape
declarations omit redundant shape comments. Array inputs do not broadcast
in this group. Invalid numerical entries produce NaNs in their result
positions, with status zero. Unequal native bridge lengths or negative C
extents give call status one. Python rejects mismatched arrays and invalid
output buffers before entering Fortran.

C array buffers must be valid, contiguous, disjoint and non-NULL, including
empty paired calls. Scalar output and status pointers must also be valid.
Caller-owned output buffers must not overlap inputs or other outputs. Python
checks dtype, shape, alignment, writability and overlap; beta output buffers
are supplied as an `out` dictionary keyed by the result names. Scalar calls
return scalar results in the same `ArrayResult(status, outputs)` structure.

## Validation

Run the focused tests from the repository root in CMD:

```bat
set SCIFORT_ELEMENTARY_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_elementary_statistical_c_api.py -v
set SCIFORT_ELEMENTARY_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_elementary_statistical_c_api.py -v
set SCIFORT_ELEMENTARY_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

The test harness resolves the changed generated modules' dependency closure
from the maintained build plan and compiles only that closure. Checked builds
use `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
Both profiles passed locally with Equation GNU Fortran 17.0.0
(20261129 experimental), GCC/G++ 17.0.0 and SciPy 1.15.3: six focused tests
per profile, including the native regression and native/C/C++ clients.

Tests cover all 64 C symbols, native/C agreement, C11/C++11 clients, installed
SciPy references, scalar/bulk/broadcast agreement, integer conversion guards,
support and probability endpoints, NaN/infinity, paired tiny tails and inverse
roots, round trips, empty batches and caller buffers. The existing native
statistical-legacy regression is also run with only its umbrella import
replaced by direct imports in a local build copy. Its assertions are unchanged.

Native numerical declarations and statements are unchanged; twenty selected
scalar procedures receive descriptions. This bounded transport change does
not require tests of unrelated modules. The full numerical suite is not run
for this batch and remains required before a release or merge.
