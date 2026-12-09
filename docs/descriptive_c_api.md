# Descriptive-statistics C and Python interfaces

Seven column-slice adapters expose existing native SEM, variation, IQR, median
absolute deviation (MAD), moment, skewness and kurtosis kernels. Python's
`api.descriptive` facade supports real numeric arrays of ranks one through
fifteen. This batch adds no numerical formulas and changes no existing C symbols.
The generator implementation is unchanged; SciFort policies stay in its bridge,
manifest and Python facade.

| Method | Default axes | Options |
| --- | --- | --- |
| `sem` | `axis=0` | Nonnegative integer `ddof=1` |
| `variation` | `axis=0` | Nonnegative integer `ddof=0` |
| `iqr` | `axis=None` | `rng=(25,75)`, scalar numeric or `"normal"` scale |
| `median_abs_deviation` | `axis=0` | Center is the median; numeric or `"normal"` scale |
| `moment` | `axis=0` | Nonnegative scalar integer `order=1`, optional scalar `center` |
| `skew` | `axis=0` | Boolean `bias=True` |
| `kurtosis` | `axis=0` | Boolean `fisher=True`, `bias=True` |

Every method accepts `nan_policy="propagate"`, `"omit"` or `"raise"`,
`keepdims=False` and an optional `out={"value": buffer}`. Results are
`ArrayResult(status, outputs)` objects, with the statistic in `outputs["value"]`.
Without kept dimensions, whole reductions return an array of scalar shape `()`.

```python
import numpy as np
from scifort import Scifort

api = Scifort("scifort.dll")
x = np.arange(24.0).reshape(2, 3, 4)
r = api.descriptive.sem(x, axis=(0, -1), keepdims=True)
assert r.status == 0
assert r.outputs["value"].shape == (1, 3, 1)
r = api.descriptive.moment(x, order=4, axis=None, center=0.0)
assert r.outputs["value"].shape == ()
r = api.descriptive.iqr(x, scale="normal")
```

## Axes, shapes and packing

Axes use NumPy numbering: an integer selects one axis, a tuple selects unique
axes, negative indices count from the end, and `None` selects all. Duplicate or
out-of-range axes are rejected. Retained axes stay in their original order;
`keepdims=True` replaces reduced extents by one. Zero extents are allowed.

Python permutes reduced axes before retained axes, packs them in Fortran order,
and calls one C adapter with a matrix `(n_obs,n_slices)`. Each column is one
complete observation vector, evaluated in Fortran by the existing vector kernel.
Results are reshaped in Fortran order. Python performs no statistical arithmetic.
Packed dimensions and the complete element count must fit a C int. Packing may
allocate a copy, and NaN omission can allocate per-slice temporaries. Performance
has not been benchmarked.

An empty tuple selects no axes and evaluates each input element as a singleton
sample: this is a **SciFort extension**, rather than an identity operation.
MAD `keepdims` and consistent tuple-axis handling, including NaN omission, are
also **SciFort extensions** relative to the tested SciPy 1.15.3 API.

Caller-owned results must have the exact result shape, native float64 dtype,
alignment, writable Fortran-contiguous storage and no overlap with the original
input. Supplied buffer identity is preserved. Inputs may be C/Fortran ordered,
strided, integer/boolean or non-native-endian real arrays; they are converted to
binary64. Complex/object/string observations and scalar inputs are rejected.

## Raw C contract

The [generated header](../include/scifort_generated_descriptive_slices.h) declares
`scifort_descriptive_METHOD_slices_f64` for each method above. Arguments start
with C ints `n_obs,n_slices` and a contiguous column-major `double *x`, followed
by method options, `nan_policy`, `double *value` and `int *status`. The generated
Fortran adapters have explicit shapes `x(n_obs,n_slices)` and `value(n_slices)`.
The native bridge retains assumed-shape arguments with reviewed readable and
structured shape contracts. See the [shape reference](descriptive_slices_shapes.md).

Every buffer/status pointer must be valid and non-NULL, including empty buffers;
inputs and outputs must not overlap. Caller memory must cover the declared
extents. Pointer validity/capacity cannot be inferred or checked by these thin
adapters. Native allocations remain inside Fortran; results are staged and
checked before publication to caller memory.

| Status | Meaning |
| --- | --- |
| 0 | Valid call; numerical NaNs/infinities follow native behavior |
| 1 | Invalid extents, enum/flag, negative ddof/order or IQR percentile endpoints |
| 2 | NaN found with rejection policy; all outputs preserved |
| 3 | Adapter detected a missing/wrong-shaped native allocation; outputs preserved |

All call-level errors preserve caller outputs. Raw `nan_policy` codes are
0 propagate, 1 omit and 2 reject. Rejection scans the complete input before
allocating results. It never invokes the native string policy `"raise"`, which
can terminate a native program. The Python facade converts status 2 into
`ValueError` for `nan_policy="raise"` and preserves supplied output buffers.

Raw flags `bias`, `fisher`, `has_center` and `normal_scale` accept only 0/1.
`has_center=0` omits the fixed center; `center` is then ignored.
`normal_scale=1` selects the existing native normal-reference divisor and ignores
the numeric scale. Otherwise that numeric scalar is used, including native
NaN/infinity/zero/negative-divisor behavior. IQR endpoints are scalar percentiles
in [0,100], and their order is immaterial. Native IQR uses type-7 (linear)
quantiles. The C boundary exposes no compiler-dependent strings or logicals.

## Numerical compatibility limits

The ABI retains the native binary64 contracts. It does not promise bit-for-bit
agreement with SciPy, and it introduces no alternative approximation.

- Integer ddof/order and scalar centers/scales are supported. Callable MAD
  centers, multiple moment orders, array-valued scales/centers and selectable
  IQR interpolation methods are not exposed in this batch.
- Native SEM returns zero for a singleton with `ddof=0`; tested SciPy imposes a
  minimum of two observations. Empty slices and insufficient degrees of freedom
  return native numerical NaNs with status zero.
- Native zeroth moment returns one for nonempty data, including a NaN/infinity
  under propagation. Omission that leaves an empty slice returns NaN; rejection
  still rejects NaNs before evaluation.
- Mean-based kernels generally return NaN for nonfinite observations; omission
  removes NaNs, not infinities. IQR/MAD retain their native quantile conventions.
- Variation is ill-conditioned near a zero mean. Native scaled/compensated means
  may differ from NumPy's mean at cancellation; a tiny nonzero native mean can
  produce a large signed finite variation where SciPy produces infinity. The
  exact native zero-mean case returns infinity for nonzero standard deviation.

## Validation

The focused tests compile only the dependency closure of the new generated
group. They compare every family with SciPy over ranks one through fifteen,
ordinary/tuple/negative/all axes, kept shapes, options, NaN omission/rejection,
empty/nonfinite/constant samples, memory layouts and caller-owned buffers.
SciPy references for MAD and empty axes are evaluated per vector where the
tested SciPy version lacks those array options. C11/C++11 clients call all seven
symbols, check ordinary values, invalid extents/options and unchanged buffers.
A native Fortran caller checks exact native/C agreement. Existing native vector
reference tests run too. No full library build or unrelated numerical suite is
required for these additions and documentation-only native changes; full
`fpm test` remains required before release or merge.

From CMD:

```bat
set SCIFORT_DESCRIPTIVE_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_descriptive_c_api.py -v
set SCIFORT_DESCRIPTIVE_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_descriptive_c_api.py -v
set SCIFORT_DESCRIPTIVE_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags: `-O0 -g -fcheck=all -fbacktrace -ftrapv`. Optimized flags: `-O3`.
Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C/C++ callers
use `-std=c11` / `-std=c++11 -Wall -Wextra -Werror`. Compiler/version and actual
local results are recorded below.

### Local results

Windows with Equation GNU Fortran/GCC/G++ 17.0.0 (20261129 experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3:

| Check | Result |
| --- | --- |
| Checked integration | 10 tests passed; added default-axis test passed separately |
| Optimized integration | 10 tests passed; added default-axis test passed separately |
| Generated pipeline | 1,195 artifacts consistent |
| C11/C++11/native Fortran import tables | Each imports all seven new C symbols |
| Native numerical source comparison | Numerical tokens unchanged |

The new default-axis test was run with the following focused commands after
the ten-test suite passed; the other test bodies were unchanged:

```bat
set PYTHONPATH=bindings\python\tests
set SCIFORT_DESCRIPTIVE_CHECKED=1
python -m unittest test_descriptive_c_api.DescriptiveTests.test_default_axes -v
set SCIFORT_DESCRIPTIVE_CHECKED=0
python -m unittest test_descriptive_c_api.DescriptiveTests.test_default_axes -v
set SCIFORT_DESCRIPTIVE_CHECKED=
set PYTHONPATH=
```

Each focused library contains six source files: kinds, math, native low-rank
statistics, named-scale constants, the new bridge and generated adapters.
Static checks cover Python syntax, JSON, source ASCII, Fortran columns, local
links and whitespace. The documented calculation examples were exercised
through the focused facade. A full shared-library construction through all
`Scifort` groups, full `fpm test`, Linux and macOS were not run.

### Pre-existing checked weighted-mean failure

An exploratory run of the full existing `test_descriptive_nan_policy.f90`
crashed with SIGSEGV at the weighted matrix `gmean` call using NaN weights
(`gmean(matrix, axis=1, weights=weights31_nan, nan_policy='omit')`). It
reproduced with the pre-change `HEAD` low-rank implementation, compiled into
a standalone executable with the checked flags above, and with the checked
native DLL. The original full regression passed in the optimized profile.
The underlying cause has not been established.

This weighted matrix mean path is outside the seven new slice adapters. The
maintained focused tests run all original vector NaN-policy assertions in a
local copy, stopping before its matrix/weighted section, plus the existing
vector SciPy-reference program. The original repository test and its assertions
are unchanged. New native/C agreement, NaN-policy and Python checks retain the
checked flags and their assertions. Weighted geometric/harmonic/power means
should begin their next ABI batch by resolving this existing checked failure.
