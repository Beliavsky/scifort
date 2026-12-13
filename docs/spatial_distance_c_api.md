# Spatial distance C and Python interfaces

All five numerical overloads of `scifort_spatial_distance` have generated
explicit-shape adapters: `point_distance`, `pdist`, `cdist`, and both ranks of
`squareform`. The first three support all 19 native metrics. See the
[native distance contract](spatial_distance.md) for formulas, parameter rules,
undefined distances and intentional SciPy differences.

```python
import numpy as np
from scifort import Scifort

sf = Scifort("path/to/scifort.dll")
d = sf.spatial.distance
x = np.array([[0., 0.], [3., 4.], [2., 1.]])
condensed = d.pdist(x)
square = d.squareform(condensed)
cross = d.cdist(x[:1], x[1:], metric="cityblock")
weighted = d.minkowski(x[0], x[1], p=3., w=[2., 1.])
```

Observations occupy rows. Arrays are converted to binary64; strided and
non-native-endian inputs are accepted. Complex inputs are rejected. The facade
returns NumPy arrays or Python floats and raises `ValueError` for nonzero
native/transport status. It preserves successful NaN/infinity results for
undefined metrics. Invalid finite parameters, NaN/infinite input data and shape
errors follow the native contract rather than SciPy's propagation behavior.

`point_distance` accepts a metric name; every supported name also exists as a
scalar convenience, such as `d.euclidean(u, v)` and `d.mahalanobis(u, v, VI=vi)`.
`V` denotes component variance and `VI` inverse covariance. `None` preserves
optional absence: `pdist`/`cdist` can estimate these statistics, while scalar
seuclidean/Mahalanobis calls require them. Only Minkowski accepts `p`; covariance
and Jensen-Shannon methods reject weights. Jensen-Shannon `base` must exceed one.
Boolean metrics interpret all finite nonzero values as true. No Python numerical
implementation or SciPy runtime dependency is added.

`squareform` accepts `force="no"`, `"tomatrix"` or `"tovector"`; `checks=False`
skips symmetry, diagonal and finiteness validation when converting a matrix.
The output remains binary64. An empty condensed vector produces a (1,1) matrix;
an empty (0,0) matrix produces an empty vector. Zero observations are allowed for
ordinary batch distances when the feature count is positive. Statistical metrics
may require additional observations to estimate covariance or variance.

## Raw interfaces and memory

[Generated C declarations](../include/scifort_generated_spatial_distance.h) and
[shape and enum guide](spatial_distance_shapes.md) define exact signatures.
`sf.spatial_distance` provides the raw generated Python `ArrayResult` interface.
Numeric results are in `outputs["values"]`; check `status` first.

C buffers are contiguous in column-major order, with observations in the first
dimension. Pointers must be valid and nonnull, including placeholders for absent
or empty arrays. Inputs and outputs must not overlap. Optional flags are 0/1;
zero preserves actual native absence. Metric strings are reviewed integer enums.
Unknown present enums and invalid flags return 9 before native execution and
leave outputs unchanged. Absent enum values are ignored.

Allocated results use caller capacities and `used_values1`/`used_values2` extents.
Insufficient capacity returns 9 and reports required extents; successful oversized
buffers are zero-padded. Used extents are zero on native failure. Ordinary real
output buffers can be zeroed before capacity/native errors, so they are not
transactional. Native invalid input returns 1; successful undefined distances
retain status 0 with NaN/infinity. No allocator, array descriptor or compiler
module layout crosses the C boundary. Independent calls can run concurrently.

## Focused validation

[Tests](../bindings/python/tests/test_spatial_distance_c_api.py) cover every metric
in scalar/condensed/cross calls, weighted methods, estimated statistics, explicit
optional presence, empty/layout cases, undefined results, invalid inputs,
capacity errors, concurrency, direct native agreement and strict C11/C++11
clients calling all five symbols. From CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_spatial_distance_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_spatial_distance_c_api -v
```

The focused fixture uses its dependency closure. Checked builds use
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use `-O3`.
Both add `-std=f2018 -fimplicit-none -Werror=implicit-interface`.
C11/C++11 clients use `-pedantic-errors -Wall -Wextra -Werror`.
