# Multi-sample hypothesis interfaces

`api.hypothesis` adds six methods to the earlier thirteen: `f_oneway`,
`bartlett`, `levene`, `fligner`, `kruskal` and `friedmanchisquare`.
The numerical implementation remains in `scifort_hypothesis_extended`.
The C adapters marshal native result fields without changing those algorithms.

## Python calls

```python
import numpy as np
from scifort import Scifort

# Use the library path from your local binding build.
api = Scifort("build/scifort.dll")
a = np.array([1., 3., 5., 7., 9., 10.])
b = np.array([2., 4., 8., 11., 13., 17., 20.])
c = np.array([3., 6., 9., 10., 12., 18.])
classical = api.hypothesis.f_oneway(a, b, c)
welch = api.hypothesis.f_oneway(a, b, c, equal_var=False)
variance = api.hypothesis.levene(a, b, c, center="median")
paired = api.hypothesis.friedmanchisquare(a, b[:6], c)
```

Supply at least two independent samples, or three paired conditions for Friedman.
Samples have ranks one through fifteen. Reduced axes default to `0`; `None`
reduces all axes, a tuple reduces several axes, and `()` retains every axis.
Negative axes work; duplicate or out-of-range axes fail. Leading singleton axes
align ranks before interpreting the axes. Retained dimensions broadcast jointly.
Independent groups may differ along the reduced axes; Friedman requires matching
extents on each reduced axis so subject coordinates remain aligned.

Every method returns `ArrayResult` with status and `statistic`/`pvalue` arrays.
Whole-array reductions produce zero-dimensional arrays; `keepdims=True` restores
singleton reduced axes. Empty retained dimensions produce empty outputs.
`nan_policy="propagate"` preserves native NaN behavior, `"omit"` deletes NaNs
independently within each group, and `"raise"` rejects NaNs before publishing
outputs. Friedman omission deletes a subject from all conditions together.
Infinities are passed through to native numerical behavior.

`out` must be a dictionary with exactly `statistic` and `pvalue`: writable,
Fortran-contiguous, native float64 arrays of the result shape. Buffers must be
disjoint from all original inputs and each other. Successful results retain
buffer identity. Invalid calls and rejected NaNs preserve every caller buffer.

Levene and Fligner accept `center="median"` (default), `"mean"` or `"trimmed"`,
and finite `0 <= proportiontocut < 0.5` (default `0.05`). SciFort's trimmed
variant removes `floor(proportiontocut*n_i)` observations from each sorted tail
to calculate the center, then computes deviations using **all** observations.
SciPy removes the trimmed observations from the subsequent test as well.
This intentional adapter compatibility limitation preserves the native API.
When Levene's deviation denominator is zero, the native routine returns NaNs;
SciPy can return an infinite statistic and zero p-value. Bartlett requires
finite positive sample variances; zero-variance groups yield native NaNs.

## C layout and ownership

Include [scifort_generated_hypothesis_groups.h](../include/scifort_generated_hypothesis_groups.h)
or the aggregate generated header. The six stable entry points are named
`scifort_<method>_slices_f64`. Dimensions and scalar flags are passed by value;
numeric arrays and the integer status are caller-owned buffers.

Independent tests receive column-major `values(n_values,n_slices)` and
`lengths(n_groups)`, with `n_groups >= 2`. Group lengths are nonnegative and
sum exactly to `n_values`. Each column concatenates groups in the same order.
There is no padding and no derived-type layout in the ABI. The bridge allocates
native `sample_group` components internally. Zero group lengths reach native
empty-sample behavior and return numerical NaNs with status zero.

Friedman receives `samples(n_groups,n_subjects,n_slices)`, with `n_groups >= 3`:
conditions vary fastest, then subjects, then batches. Subject and batch extents
may be zero. Outputs are vectors of length `n_slices`. A zero batch extent
performs validation without evaluating any numerical slices.

Flags: `equal_var=1` selects classical ANOVA and `0` Welch; `center_code=0/1/2`
selects median/mean/trimmed. `nan_policy=0/1/2` means propagate/omit/reject.
Status `0` means successful transport (including native numerical NaNs), `1`
invalid call, `2` rejected NaN, and `3` unexpected staged output shape.
All outputs are staged before any caller copy. Numerical degeneracy, such as
constant or insufficient samples, preserves the native NaN/infinity contract.

Inputs and outputs must be valid, suitably aligned, nonoverlapping buffers of
the declared sizes. These explicit-shape adapters do not validate C pointers
or discover their allocation size. Do not pass null pointers as array buffers;
use valid dummy storage for zero extents. Do not alias output arrays or inputs.

## Integer safety limits

These conservative call-level bounds protect existing default-integer native
expressions; they apply **before** NaN omission and even to zero-batch calls.
They are adapter limits, not claims about mathematical sample-size limits.

- Packed counts must fit a C `int`. Independent packed length is at most
  `huge(default_integer)/2`, protecting pooled rank indices and offset arithmetic.
- Kruskal packed length is at most `1290`, protecting the native integer cube
  in tie corrections on the supported 32-bit-default-integer build.
- Welch requires `n_groups*n_groups <= huge(default_integer)`.
- Friedman requires `3 <= k <= 1290` and `k*(k*k-1)*n_subjects` to fit a default
  integer. For `k >= 3`, this also bounds its other integer denominators and
  cubic tie counts.

The Python facade checks these bounds before packing arrays. The bridge repeats
them for direct C calls, using division checks to avoid overflowing while
validating. These bindings target matching 32-bit C/default integers and binary64.
See the [reviewed bridge shapes](hypothesis_groups_shapes.md).

## Focused validation

From CMD:

```bat
set SCIFORT_HYPOTHESIS_CHECKED=1
python -m unittest discover -s bindings/python/tests -p test_hypothesis_groups_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=0
python -m unittest discover -s bindings/python/tests -p test_hypothesis_groups_c_api.py -v
set SCIFORT_HYPOTHESIS_CHECKED=
build\cabi-generator-venv\Scripts\python.exe tools/cabi_generator/pipeline.py bindings/cabi_config/pipeline.json --check --timing
```

Checked flags: `-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized: `-O3`.
Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
The focused fixture reuses the prior per-object hypothesis cache and extends its
dependency closure with the two group adapters. Tests cover ordinary SciPy
references, independently calculated Welch/trimmed-center formulas, ragged
groups, ranks one through fifteen, axes, broadcasting, independent/paired
omission, invalid options/counts, native degeneracies and caller-buffer canaries.
Native/C comparisons and C11/C++11 callers exercise all six new symbols;
the previous nineteen hypothesis checks are inherited without removing assertions.

Native source changes are comments only. Full `fpm test` is required before
merge or release; all-group library builds and Linux/macOS are outside this
focused check.

Windows validation on 2026-12-09 used Equation GNU Fortran/GCC/G++
17.0.0 (20261129 experimental), Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3.
The focused closure contains 64 sources, including the native descriptive
dependencies. Only the affected adapters, their numerical providers and
integration paths are exercised; unrelated modules are outside this scope.

| Check | Result |
| --- | --- |
| Checked integration | 26 tests passed with bounds, runtime and integer-overflow checks |
| Optimized integration | 26 tests passed at `-O3` |
| Native/C/C++ clients | Passed in both profiles; all six new symbols exercised |
| Original native hypothesis programs | Both passed with all assertions retained |
| Generated pipeline | 1,215 artifacts consistent |
| Native numerical source | Executable tokens and imports unchanged |
| Existing generated classes/raw methods | Preserved; six methods added to the existing group |

The zero-denominator Levene case is tested against the documented native
behavior. Ordinary SciPy comparisons use nondegenerate samples rather than
assuming agreement for that case. Native/C checks also cover both ANOVA
variants and all three center choices with and without NaN omission.
