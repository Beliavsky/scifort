# Owned spatial indexes and geometry

The generator exposes existing native KD-tree, convex-hull, halfspace and
spherical-Voronoi providers through explicit C buffers and opaque owners.
Python supplies deterministic release, copied arrays and zero-based indices.
All distances, searches and geometry calculations remain in Fortran.

| Raw Python group | Entries | Coverage |
| --- | ---: | --- |
| `api.spatial_geometry_ownership` | 8 | Create/destroy pairs for four native types |
| `api.spatial_hull` | 10 | Construction, validity and all eight public components |
| `api.spatial_halfspace` | 12 | Construction, validity and all ten public components |
| `api.spatial_voronoi` | 13 | Construction, validity, regions, both measure methods and all eight public components |
| `api.spatial_kdtree` | 18 | Both constructors and every native method; four choices of optional query-distance outputs |

Signatures and dimensions are generated in the
[ownership](spatial_geometry_ownership_shapes.md), [hull](spatial_hull_shapes.md),
[halfspace](spatial_halfspace_shapes.md), [Voronoi](spatial_voronoi_shapes.md) and
[KD-tree](spatial_kdtree_shapes.md) guides.

## Python objects

```python
import numpy as np

points = np.array([[0., 0.], [1., 0.], [0., 1.]])
with api.spatial.ConvexHull(points) as hull:
    print(hull.volume, hull.simplices)  # area 0.5; zero-based facet indices

with api.spatial.KDTree(points) as tree:
    print(tree.query([.1, .2], k=2))    # selected-norm distances, zero-based indices
    print(tree.query_pairs(1.))
    print(tree.count_neighbors(tree, [0., 1.]))  # exact int64 vector
    print(tree.query_ball_tree(tree, 1.))

halfspaces = np.array([[1., 0., -1.], [-1., 0., -1.],
                      [0., 1., -1.], [0., -1., -1.]])
with api.spatial.HalfspaceIntersection(halfspaces, [0., 0.]) as polytope:
    print(polytope.intersections)

sites = np.vstack((np.eye(3), -np.eye(3)))
with api.spatial.SphericalVoronoi(sites) as diagram:
    print(diagram.regions)
    print(diagram.calculate_areas())
```

The lowercase aliases `convex_hull`, `kd_tree`, `halfspace_intersection` and
`spherical_voronoi` match the native factory names. Returned `ConvexHull`,
`KDTree`, `HalfspaceIntersection` and `SphericalVoronoi` classes are also exported
from `scifort`. Use their configured factories at `api.spatial` to construct them.
All support `with`, `close()`, `closed` and `valid`. Copies and pickling of opaque
owners are rejected. Successful constructors own copies; modifying a returned
array does not modify the native object. Calls after close raise an exception.

Hull, halfspace and Voronoi geometry supports dimension two or three. Hulls and
spherical diagrams require at least `dimension+1` sites and full-dimensional,
nondegenerate geometry. Halfspace intersections must be bounded, with a supplied
strictly feasible interior point. Halfspaces use rows `[normal, offset]` and
`normal @ point + offset <= 0`. Native tolerance and degeneracy rules remain
authoritative; this is not Qhull's implementation or its full option surface.

Python facet/equation arrays have one facet per row. Hull `vertices`, `simplices`
and `neighbors`, halfspace `dual_facets`/`dual_vertices`, and Voronoi `simplices`,
`regions`, `region_vertices` and CSR `region_offsets` use zero-based indices.
Getter arrays are independent copies. Facet triangulations, ordering and tied
witness choices can differ from SciPy even when the geometric result agrees.

Voronoi constructor options `radius`, `center` and `threshold` default to native
values when None. Sites must lie on the specified circle/sphere and satisfy its
separation tolerance. `calculate_areas()` follows the native/SciPy meaning:
spherical areas in 3D and hull-edge arc lengths in 2D. `region_measures()` is a
**SciFort extension**, giving measures per generator also for circular cells.
The 2D edge measures follow native facet order, which can differ from SciPy's.

## KD-tree conventions and limits

Sites have shape `(n, dimension)`, with both extents positive. Scalar or per-axis
`boxsize` selects periodic lengths; zero disables wrapping on that axis. Periodic
sites must lie in `[0, boxsize)` for positive lengths. Query coordinates may wrap
outside that interval. Python retains a private input copy for `data` and
`clone()`; `data` returns a copy. Cloning rebuilds the native tree deterministically.
Calls with the same tree as both operands use an independent clone, because raw
C owned-handle arguments must be distinct. This can add construction cost.

The current native query API accepts one coordinate vector per call. It supports
Minkowski orders `p >= 1`, including positive infinity, and exact ties prefer the
lowest original site index. Python None preserves the native Euclidean default.
`query(x, k=1)` returns scalar distance/index for k=1 and arrays otherwise;
`1 <= k <= n` is required. Missing neighbors are not padded. `nearest` is a
**SciFort extension** returning just the index. Ball queries are inclusive and
return indices in original input order. Pair queries offer sets or NumPy arrays.

`count_neighbors` counts ordered source/destination pairs, including diagonal
pairs when a tree is compared with itself. Unweighted scalar results are Python
integers and vector results are NumPy int64; they never pass through binary64.
`weights=(weights_self, weights_other)` selects native weighted counting; either
side can be None for unit weights. A single weight vector is accepted for a
self comparison. Arbitrary radius order is supported for cumulative counting;
`cumulative=False` requires nondecreasing radii and returns disjoint bin counts.
Empty radius vectors are permitted. Weights and radii are finite and weights
must match the corresponding site count.

The `return_visited` options are **SciFort extensions** exposing native evaluation
counts. `query_ball_tree(..., return_csr=True)` is a **SciFort extension** returning
zero-based CSR offsets and indices. `sparse_distance_matrix` returns a dictionary
by default, so the interface requires only NumPy; this differs from SciPy's
default sparse-matrix return. Its `output_type='coo'` option is a **SciFort
extension** returning `(row, column, distance)` arrays, including explicit zeros.

## Raw C/native contracts

Raw C arrays use contiguous column-major storage. Native hull `simplices` and
`neighbors` are `(dimension, facets)`, equations are `(dimension+1, facets)`, and
the halfspace dual arrays use the analogous layout. Point/intersection arrays
have coordinates in columns. All raw site, facet, region and CSR indices are
one-based. The Python layer alone transposes facets and subtracts one.

Every buffer and scalar-output pointer must be valid, including zero-capacity
buffers. Buffers must not overlap and owned handle arguments must be distinct,
live and of the reviewed type from the same library. Never dereference a handle,
duplicate ownership or release it twice. The configured destructors invalidate
aliases. Successful component getters copy storage and zero-pad excess capacity.

Capacity arguments and `used_*` extents permit sizing calls with zero capacity.
Status 9 from an otherwise valid sizing call reports required extents; allocate
and retry. Only those extent metadata outputs are usable on such a failure.
Other numeric results are unreadable on errors. Status 0 means success; native
status 1 means invalid/unsupported geometry or requests. Adapter status 9 also
covers invalid shapes, flags and handle aliasing; adapter allocation failures use
8. Failed constructors preserve previous destinations.

The four query entries preserve native optional-output choices: `query` requests
both distance forms, `query_indices` neither, and `query_squared` or
`query_distances` only the named form. The legacy Euclidean search path remains
available when unsquared distances and p are absent. `distance2` is the square of
the selected norm. Optional `visited` outputs are always present at the C boundary.
KD-tree internal incomplete-search failures return status instead of terminating
the calling process.

## Focused verification

The interface regression covers all 61 entries, independent pairwise searches,
installed SciPy geometry references, every public component, capacity probes,
rollback, periodicity, weighted/bin counts, integer results above 32-bit range,
copying/lifetime rules, concurrent owners and strict C11/C++11 clients. Native
checks include the four hull/halfspace/Voronoi programs, all four KD-tree programs,
RBF and both scattered-interpolation programs through the real public modules.

From CMD:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_owned_geometry_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_owned_geometry_c_api -v
```

The fixture compiles only the affected dependency closure. Checked flags include
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized uses `-O3`. Both use
`-std=f2018 -fimplicit-none -Werror=implicit-interface`.
