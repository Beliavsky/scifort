# Clustering C and Python interfaces

All 58 numerical overloads in the two native clustering providers have generated
Fortran forwarding procedures, C adapters/headers and raw Python methods.
The reusable generator handles buffers, optional presence, state transport and
record results. The numerical algorithms remain in the existing native modules.

| Raw group | Overloads | Native provider | Buffer contracts |
| --- | ---: | --- | --- |
| `cluster_vq` | 12 | [Whitening, VQ and k-means](../src/cluster_vq.f90) | [Shapes](cluster_vq_shapes.md) |
| `cluster_hierarchy` | 46 | [Hierarchical clustering](../src/cluster_hierarchy.f90) | [Shapes](cluster_hierarchy_shapes.md) |

Reviewed recipes live in `bindings/cabi_config/forwarding/`, with matching
C/Python policies in `bindings/cabi_config/`. The
[generator workflow](../tools/cabi_generator/README.md) regenerates the checked-in
interfaces. [Python conveniences](../bindings/python/scifort/cluster.py) adapt
NumPy arrays and indexing; they do not implement clustering updates or metrics.

## Python use

```python
import numpy as np
from scifort import Scifort

api = Scifort("path/to/scifort.dll")
x = np.array([[0., 1.], [1.2, .1], [3., 2.], [6.3, 1.3], [9., 3.7]])
scaled = api.cluster.vq.whiten(x)
labels, distances = api.cluster.vq.vq(x, x[[0, -1]])
state = api.rng(123)
centers, labels = api.cluster.vq.kmeans2(x, 2, minit="++", state=state)

z = api.cluster.hierarchy.linkage(x, method="average")
clusters = api.cluster.hierarchy.fcluster(z, 3., criterion="distance")
root, nodes = api.cluster.hierarchy.to_tree(z, rd=True)
layout = api.cluster.hierarchy.dendrogram(z)  # numerical geometry, no plot
```

Real data are converted to binary64. Observations are rows and features are
columns; one-dimensional VQ/k-means input represents scalar observations.
NumPy views and non-native byte order are supported. Native numerical methods
require finite, nonempty observations. Complex data are rejected.

Whitening leaves constant features unchanged. VQ returns zero-based center
indices and Euclidean distances. `kmeans2` performs a fixed number of Lloyd
updates; `kmeans` uses the native mean-distance convergence rule and removes
empty centers. Initial-center arrays select the deterministic overloads.
Count-based initialization requires an explicit library-bound state; there is
no hidden default RNG. Native MRG32k3a streams differ from NumPy/SciPy generators,
so an equal integer seed does not promise equal randomized initial centers.
Snapshots can be saved/restored with `state.state` and `state.set_state(...)`.

`missing="warn"` reports native empty-cluster completion as a Python
`RuntimeWarning` and returns the usable centers/labels. `missing="raise"`
raises `ValueError`. `max_iterations` on `kmeans` is a **SciFort extension**.
The Python `kmeans2` default `minit="random"` follows SciPy naming/conventions;
the raw native count overload retains its own default initialization (`points`).
Native options omitted from the Python signatures, such as a disabled finite
check or a `kmeans2` convergence threshold, are not silently emulated.

## Hierarchy conventions

`api.cluster.hierarchy` provides linkage and all seven named linkage methods;
flat-cluster dispatch and its specific criteria; inconsistency and maximum
statistics; cophenetic values/correlation; cuts, leaf ordering and validators;
MATLAB table conversions, leaders, copied trees and dendrogram geometry.
Condensed distances are distinguished from observation matrices by input rank.

| Value | Python convenience | Raw C/Python and native Fortran |
| --- | --- | --- |
| Linkage child IDs, leaves, tree IDs and leader-node IDs | Zero-based | One-based |
| Missing tree child/parent | `None` | Zero |
| VQ/k-means assignments | Zero-based | One-based |
| `fcluster` assignments | One-based, as in SciPy | One-based |
| `cut_tree` assignments | Zero-based | One-based |
| Arbitrary labels passed to `leaders`/`is_isomorphic` | Retained | Retained |
| `maxRstat` column | Zero-based | One-based |

`ClusterNode` objects contain copied IDs, distances, counts and parent/child
references; they retain no native allocations. Leaf traversal is available with
`root.pre_order()`. Dendrograms return `leaves`, `icoord` and `dcoord`.
The copied node's `parent` reference is a **SciFort extension**.
Only untruncated geometry and native child-sorting options are supported;
`no_plot` must be true. Plotting, colors and labels are left to the application.

The native validators deliberately reject nonfinite statistics. Flat partition
label numbering and equally optimal leaf orientations can differ from SciPy;
the corresponding partition or ordering objective is the numerical contract.
Method-specific constraints and native metric acceptance remain authoritative in
the source documentation. The interface does not add SciPy-only metric options.

## C buffers and state

Include `scifort_generated_cluster_vq.h`,
`scifort_generated_cluster_hierarchy.h`, or the aggregate generated header.
Explicit extents describe contiguous column-major caller-owned buffers. Every
pointer must be valid and nonnull, including placeholders for absent or empty
arrays; inputs/outputs/state buffers must not overlap. Optional flags are 0 or 1.
The generated shape guides record scalar string enums. No descriptors, native
logical representation, allocator or derived-type layout crosses C.

Allocated results use caller capacities and integer used extents. Tree records
are separate numeric vectors (`id`, `left`, `right`, `parent`, `count`,
`distance`) with one `nodes_used` count. Dendrogram components have independent
used extents. The native function is evaluated once, all capacities are checked
before component values are published, and unused result capacity is zero-filled.
Real capacity buffers may already be zeroed when a native/capacity error is
reported; these methods do not promise transactional ordinary outputs.

For ordinary allocated/numeric methods, `native_code` separates numerical
completion from transport status: native 0 means success, 1 invalid input, and
2 an empty cluster where applicable. Tree/dendrogram and whitening methods retain
native failure directly in `status`. Transport/capacity/enum failures use 9;
invalid serialized RNG state uses 3. Check status before interpreting results.

Randomized overloads use the existing caller-owned int64 state codec. Invalid
serialized state is rejected before native execution, preserving state and result
buffers. After native execution, state advancement is retained even on numerical
or capacity failure. Size output buffers correctly or snapshot state before a
call that may need retrying. Independent streams may run concurrently; C callers
must synchronize shared state. Python's state wrapper supplies locking.

## Validation and commands

The [integration test](../bindings/python/tests/test_cluster_c_api.py) exercises
all 58 raw overloads, SciPy/structural references, direct native RNG-stream
agreement, Python index conversion, views/endian handling, optional statistics,
warning/error behavior, concurrent calls and strict C11/C++11 clients. Existing
native clustering/distance programs cover their original numerical contracts.

From CMD, with generated artifacts current:

```bat
set PYTHONPATH=bindings\python;bindings\python\tests
set SCIFORT_QUADRATURE_CHECKED=1
python -m unittest test_cluster_c_api -v
set SCIFORT_QUADRATURE_CHECKED=0
python -m unittest test_cluster_c_api -v
```

The fixture builds only its 21-source dependency closure. Checked Fortran uses
`-O0 -g -fcheck=all -fbacktrace -ftrapv`; optimized Fortran uses `-O3`.
Both use `-std=f2018 -fimplicit-none -Werror=implicit-interface`. C/C++ clients
use `c11`/`c++11` and `-pedantic-errors -Wall -Wextra -Werror`.
