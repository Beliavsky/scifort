# Image measurements, morphology and distance interfaces

All 33 numerical overloads in the five providers below have generated
explicit-shape Fortran forwarding procedures, C adapters/headers and raw Python
methods. The Python conveniences extend `api.ndimage`, alongside the existing
[spline interfaces](nd_spline_c_api.md). Numerical work remains in Fortran.

| Raw group | Overloads | Native provider | Shape contracts |
| --- | ---: | --- | --- |
| `ndimage_measurements` | 16 | [Region measurements](../src/ndimage_measurements.f90) | [Shapes](ndimage_measurements_shapes.md) |
| `ndimage_morphology` | 12 | [Binary morphology](../src/ndimage_morphology.f90) | [Shapes](ndimage_morphology_shapes.md) |
| `ndimage_distance` | 2 | [Euclidean/brute-force distance](../src/ndimage_distance.f90) | [Shapes](ndimage_distance_shapes.md) |
| `ndimage_chamfer` | 2 | [Discrete/weighted distance](../src/ndimage_chamfer.f90) | [Shapes](ndimage_chamfer_shapes.md) |
| `ndimage_watershed` | 1 | [Watershed IFT](../src/ndimage_watershed.f90) | [Shapes](ndimage_watershed_shapes.md) |

Each group has a reviewed configuration under `bindings/cabi_config/forwarding/`
and a C/Python policy in `bindings/cabi_config/`. The forwarding generator and
[C/Python pipeline](../tools/cabi_generator/README.md) regenerate their artifacts,
rather than maintaining manual foreign wrappers. Project-specific NumPy conventions live
in [the Python layer](../bindings/python/scifort/_ndimage_regions.py).

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
image = np.arange(20.0).reshape(4, 5)
foreground = image > 8
expanded = api.ndimage.binary_dilation(foreground)
labels, count = api.ndimage.label(expanded)
means = api.ndimage.mean(image, labels, np.arange(1, count + 1))
centers = api.ndimage.center_of_mass(image, labels, [1])
distance, sites = api.ndimage.distance_transform_edt(
    foreground, sampling=[0.5, 1.0], return_indices=True)
boxes = api.ndimage.find_objects(labels)
locations = api.ndimage.value_indices(labels, ignore_value=0)
```

Conveniences accept NumPy views and non-native byte order. Image ranks are 1
through 15 with positive extents. Real images use binary64; explicit region IDs,
integer results and markers use the native C-int range. Labeling treats nonzero
samples as foreground and can therefore convert larger integer samples to masks
without changing their meaning. Complex image samples are not accepted by these
five native providers.

Python axes and coordinates are zero-based. Region centers and positions,
nearest-site coordinates, object slices, value-index coordinates and selected
axes are translated at the Python boundary. Raw C/Python methods retain native
one-based coordinates and column-major storage. Convenience failures raise
`ValueError` for nonzero native/transport status; callback exceptions retain
their original identity. Raw methods expose status and outputs separately.

## Region measurements

`sum_labels` (also `sum`), `mean`, `variance`, `standard_deviation`, `minimum`,
`maximum`, `center_of_mass`, `minimum_position`, `maximum_position` and `extrema`
accept optional integer `labels` and scalar/vector `index`. Without labels the
whole image is measured; without `index`, supplied labels select positive IDs.
Explicit IDs may be zero, negative, duplicated or missing. Indices are scalar or
one-dimensional; conveniences do not broadcast higher-rank index arrays.

Scalar selections produce scalars or coordinate tuples; vector selections
produce arrays or lists of tuples. Variances use the population divisor.
Missing means/variances/standard deviations are NaN, while missing sums and
extrema values are zero. Native zero position sentinels become `(-1, ..., -1)`;
this intentionally differs from SciPy's missing-position fallback. Zero total
mass preserves the native NaN/signed-infinity center behavior. Region intensity
methods reject nonfinite input samples through native status 1.

`histogram(x, min, max, bins, labels=None, index=None)` returns histogram arrays;
vector selections return an object array, with `None` for missing regions.
The final bin includes `max`. Missing-region detection uses the native count
method so a present region whose values are all outside the interval still
returns a zero histogram. `count_labels(labels, index)` is a **SciFort extension**
for direct selected-region pixel counts.

`labeled_comprehension(x, labels, index, func, default=0.)` invokes a synchronous
real-vector to real-scalar callback for each nonempty requested region. Missing
regions return `default`; duplicate requests invoke the function separately.
Callback samples follow deterministic C point order and are independent,
read-only NumPy vectors. Order-dependent callbacks need not match SciPy's
internal grouping order. Permutation-invariant reductions agree for shared
mathematical behavior. The convenience returns binary64 results and does not
implement `out_dtype` or `pass_positions` options.

`find_objects(labels, max_label=0)` returns slices or `None` for positive labels
1 through the chosen maximum. Nonpositive `max_label` infers the image maximum.
`bounding_boxes(labels, index)` is a **SciFort extension** selecting arbitrary
signed IDs directly. `value_indices(x, ignore_value=None)` returns a dictionary
mapping integer values to tuples of coordinate vectors in C point order.

The raw `value_indices` method uses caller capacities for `values`, `starts`
and `coordinates`. The respective `*_used1`/`*_used2` scalar outputs report actual
native extents after successful native computation, including status 9 for
insufficient capacity. Result buffers are initialized to zero; a short capacity
does not publish a partial result. Python allocates upper bounds of `n`, `n+1`
and `(rank,n)` and trims by the returned extents. An ignored-only image produces
an empty dictionary.

## Binary morphology

`binary_dilation`, `binary_erosion`, `binary_opening`, `binary_closing`,
`binary_fill_holes`, `binary_propagation` and `binary_hit_or_miss` call the native
logical-image routines. Numeric masks are converted by their nonzero predicate.
Opening and closing preserve an optional editable-pixel mask at each stage.
Iteration counts below one request convergence where supported natively.
`binary_propagation` supplies an all-true propagation mask when none is given.

Methods exposing `axes` use zero-based axes, including negative axis indices and an
empty selection. Compact footprints have one dimension per selected axis;
origins follow the caller's axis order. Source and compact-footprint ranks are
independently dispatched by the generator. Footprints can have positive even or
odd extents, subject to the native 50,000-entry limit and origin bounds.

`label` dispatches logical, integer and real overloads and returns `(labels,
count)`. Python renumbers components by their first C-order appearance, matching
NumPy/SciPy traversal conventions; raw methods retain native Fortran-order IDs.
Selected-axis labeling and footprints wider than SciPy's labeling stencil are
**SciFort extensions**. Native labeling requires a centrosymmetric offset set.
The optional `connectivity` parameter exposes native default-neighborhood
selection and is ignored when a custom footprint makes it unnecessary.

`generate_binary_structure(rank, connectivity=1)` fills a `(3,)*rank` footprint
and clamps connectivity using native rules. `iterate_structure(structure,
iterations, origin=None)` computes native iterated footprints, returning a
scaled origin when supplied. The native 20,000,000-output-entry limit applies.
Conveniences do not expose SciPy's `output` or `brute_force` parameters; raw
generated methods provide caller-owned output buffers.

### Asymmetric hit-or-miss correction

Interface comparisons exposed a native background-offset reflection error.
For `x=[1,1,0,0,1]`, a center foreground point and a miss point one position to
its right must match `[0,1,0,0,1]`; the previous implementation sampled the left
neighbor instead. The correction removes one offset negation and preserves the
existing zero exterior, origins, status codes and public signatures. Tests cover
odd/even footprints, shifted backgrounds and a direct two-dimensional pattern
reference. The regression fails against the old library and passes against the
corrected library. No additional numerical composition is done in Python.

Pattern placement is checked against the public
[SciPy hit-or-miss specification](https://docs.scipy.org/doc/scipy-1.15.3/reference/generated/scipy.ndimage.binary_hit_or_miss.html);
the correction is an independent change to SciFort's existing kernel call,
without copying SciPy implementation code.

## Distances and watershed

`distance_transform_edt` supports scalar/per-axis sampling and optional nearest
sites. `distance_transform_bf` exposes Euclidean, taxicab and chessboard metrics.
`distance_transform_cdt` exposes taxicab/chessboard distances; its Python default
is chessboard, while an absent raw metric retains the native taxicab default.
Positive per-axis taxicab `axis_weights` are a **SciFort extension**.

`distance_transform_weighted_cdt(x, weights, return_indices=False)` is a
**SciFort extension** for directed integer shortest-path costs. Its three-wide
stencil contains nonnegative costs, with zero at the center; zero elsewhere
forbids a move. These are actual movement costs, unlike SciPy's custom binary
chamfer masks. Unreachable weighted sites have distance -1 and coordinate -1.
Native weighted work/size/cost limits and brute-force pair limits remain active.

Distance conveniences support `return_distances`/`return_indices` where shown in
their signatures. Nearest-site ties can differ from SciPy, while still attaining
the same distance. No-background EDT uses its documented virtual site; brute
force retains its large-distance sentinel, and discrete transforms retain their
native no-background behavior. Site outputs are meaningful only where the
corresponding native distance convention defines a site.

`watershed_ift` accepts integer intensities in 0..65535 and signed markers.
The native default checks actual grid coordinates. The **SciFort extension**
`legacy_linear_bounds=True` enables the existing compatibility behavior for
historical SciPy edge wrapping, which can affect boundary labels. Neighborhood
and marker conventions otherwise remain native.

## C buffers and validation

Headers are `include/scifort_generated_ndimage_*.h`. All buffers, including empty
buffers and status/output pointers, must remain valid as documented in each
header. Buffers are contiguous, column-major, correctly typed and nonoverlapping.
Shape vectors and integer masks use C `int`; masks encode false as 0 and true as
1. Fortran descriptors and logical layouts never cross the C boundary.

Presence flags distinguish absent inputs from present-empty inputs. Required
logical outputs use `publish_on_error: false`; their stages are read/copied only
on status 0. Optional outputs also publish only on success. Other raw numerical
outputs should be consumed only according to their documented success/metadata
contracts. Statuses are native 0 success, 1 invalid input and 2 resource limit
where applicable, plus transport 9 and logical/output allocation 8. Scalar
reduction C callbacks return a double and have no integer error-return channel.

The focused tests exercise all 33 numerical overloads through generated symbols,
real SciPy references, deterministic callback order, shortest-path cross-checks,
nearest-site witnesses, rank-15/compact-footprint calls, error/encoding/capacity
contracts, concurrency, strict C11/C++11 clients and five native regressions.
Native regression copies narrow umbrella imports to the two actual providers;
the new hit-or-miss regression imports its provider directly.

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_ndimage_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_ndimage_c_api -v
```

Local compiled checks use GNU Fortran/GCC/G++ 17.0.0 20261129 (experimental),
Python 3.13.3, NumPy 2.2.6 and SciPy 1.15.3 on Windows. Checked flags are
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized builds use `-O3`; both add
`-std=f2018 -fimplicit-none -Werror=implicit-interface`. This bounded test scope
covers the changed providers and integration paths. The full suite remains a
separate requirement before release or merge.

Regenerate forwarding procedures first, then the C/Python/build artifacts:

```bat
for %g in (ndimage_chamfer ndimage_distance ndimage_measurements ndimage_morphology ndimage_watershed) do build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\forward_bridges.py bindings\cabi_config\forwarding\%g.json
build\cabi-generator-venv\Scripts\python.exe tools\cabi_generator\pipeline.py bindings\cabi_config\pipeline.json --timing
```

These are interactive CMD commands; use `%%g` inside a batch file. Add `--check`
to the forwarding commands and the pipeline command to verify reproducibility
without rewriting artifacts. Ordinary library builds use checked-in sources
and do not need to run the generator.
